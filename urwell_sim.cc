#include "Garfield/ComponentComsol.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/GeometrySimple.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/AvalancheMC.hh"
#include "Garfield/ViewField.hh"
#include "Garfield/ViewDrift.hh"
#include "Garfield/ViewSignal.hh"
#include <iostream>
#include <iomanip>
#include <ctime>
#include <vector>
#include <array>
#include "Garfield/ViewFEMesh.hh"
#include "Garfield/TrackHeed.hh"

#include "TApplication.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TGraph.h"
#include "TAxis.h"

using namespace Garfield;

// ---------------------------------------------------------------------
// Performance switches. Flip these off for fast/batch runs where you
// only care about totals and the induced signal, not the drift-line
// picture. Storing/plotting every electron and ion trajectory is the
// main memory/time cost of EnableDriftLines()+EnablePlotting(); the
// mesh canvas is only meaningful when drift lines are stored, so it's
// gated by the same flag.
// ---------------------------------------------------------------------
static constexpr bool kStoreDriftLines = false;   // EnableDriftLines() on avalanche + ion drift
static constexpr bool kShowMeshPlot    = false;   // draw cMesh (geometry + drift lines)

// Ion drift-line integration step size [cm]. Finer = more accurate but
// slower; only matters when kStoreDriftLines is true, but also affects
// the granularity/cost of the ion transport integration itself.
static constexpr double kIonStepSize = 2.e-3;

// ---------------------------------------------------------------------
// Weighting field switch.
//   true  -> load the time-dependent (dynamic) weighting potential from
//            COMSOL via SetDynamicWeightingPotential(), and enable the
//            Sensor's delayed-signal machinery on top of it. This is
//            what's needed to see the resistive-layer/DLC charge
//            spreading contribution, but it is the more expensive path
//            (every drift/avalanche step now also touches the delayed
//            signal), especially for large TrackHeed avalanches.
//   false -> load the static weighting field via SetWeightingField()
//            instead -- prompt-only signal, no delayed component, much
//            cheaper. Good for fast gain/geometry debugging runs where
//            the resistive spreading isn't what you're checking.
// All delayed-signal setup, diagnostics, and plots below are gated on
// this single flag, so flipping it is the only thing you need to do.
// ---------------------------------------------------------------------
static constexpr bool kUseDynamicWeightingField = false;

// ---------------------------------------------------------------------
// Number of time points used for the DELAYED signal calculation only.
// This is independent of nSteps (the prompt-signal bin count below).
// Every drift/avalanche step's delayed contribution gets distributed
// across this many time points, so it's the dominant cost multiplier
// for large avalanches (e.g. TrackHeed alpha tracks with millions of
// electrons/ions). We've confirmed the delayed weighting potential only
// varies meaningfully on a ~10-50 ns scale and plateaus by ~100 ns, so
// it doesn't need fine (0.1 ns) binning -- a coarser grid here costs
// essentially no physical accuracy while cutting runtime by roughly
// nSteps / kNumDelayedSteps. Raise this back up if you ever need finer
// time resolution specifically on the delayed/resistive component.
// Only used when kUseDynamicWeightingField is true.
// ---------------------------------------------------------------------
static constexpr int kNumDelayedSteps = 4;   // was implicitly 2000 (== nSteps)

// ---------------------------------------------------------------------
// Electron source switch.
//   true  -> use TrackHeed to generate a realistic alpha-particle track
//            and take its ionization clusters as the starting electrons.
//   false -> skip TrackHeed entirely and avalanche a manually specified
//            list of electron starting points instead (see
//            kManualElectrons below). Useful for single-electron gain
//            studies, scans over starting position, or fast debugging
//            without paying the cost of TrackHeed cluster generation.
// ---------------------------------------------------------------------
static constexpr bool kUseTrackHeed = true;

// x, y, z [cm], t [ns] for each manually seeded electron. Only used
// when kUseTrackHeed is false. Add/remove entries as needed, e.g. to
// scan across the gap or repeat the same point N times for statistics.
struct ElectronSeed { double x, y, z, t; };
static const std::vector<ElectronSeed> kManualElectrons = {
  {0., 0., 0.16, 0.},
  {0., 0., 0.10, 0.},
  {0., 0., 0.03, 0.},
};

// ---------------------------------------------------------------------
// Simple in-place progress bar with elapsed time / ETA. Call once per
// completed item; it rate-limits its own printing internally via
// progressEvery so it doesn't flood stdout for million-electron runs.
// ---------------------------------------------------------------------
void PrintProgressBar(size_t done, size_t total, std::time_t tStart) {
  const double frac = total > 0 ? double(done) / double(total) : 1.;
  const double elapsed = std::difftime(std::time(nullptr), tStart);
  const double eta = frac > 0. ? elapsed / frac - elapsed : 0.;

  const int barWidth = 40;
  const int filled = static_cast<int>(frac * barWidth);

  // std::fixed/std::setprecision below are STICKY manipulators -- they
  // permanently change std::cout's formatting for every print that comes
  // after this function returns, not just this call. Save the current
  // state and restore it before returning so nothing downstream (e.g.
  // "Total integrated charge on anode: " << totalCharge) gets silently
  // reformatted as a 0-decimal fixed-point number.
  const std::ios_base::fmtflags oldFlags = std::cout.flags();
  const std::streamsize oldPrecision = std::cout.precision();

  // NOTE: prints a normal newline-terminated line rather than an
  // in-place "\r" overwrite. Garfield/TrackHeed/Magboltz print a lot of
  // their own diagnostic messages during the avalanche loop, and those
  // were constantly clobbering an in-place progress bar before you ever
  // saw it. A plain scrolling line survives that interleaving -- you'll
  // see it appear in your terminal/log every progressEvery electrons.
  std::cout << ">>> PROGRESS [" << std::string(filled, '=')
            << std::string(barWidth - filled, ' ') << "] "
            << std::fixed << std::setprecision(1) << (frac * 100.) << "%  "
            << "electron " << done << "/" << total
            << std::setprecision(0)
            << "   elapsed=" << elapsed << "s"
            << "   ETA=" << eta << "s" << std::endl;

  std::cout.flags(oldFlags);
  std::cout.precision(oldPrecision);
}

int main(int argc, char* argv[]) {
  TApplication app("app", &argc, argv);

  // ---- 1. Real field (drift/avalanche) ----
  ComponentComsol* fmReal = new ComponentComsol();
  fmReal->Initialise("mesh_real.mphtxt", "dielectrics.dat",
                      "field_real.txt", "mum");

  // ---- 2. Gas ----
  MediumMagboltz* gas = new MediumMagboltz();
  gas->SetComposition("ar", 80., "co2", 20.);
  gas->SetTemperature(293.15);
  gas->SetPressure(760.);
  gas->Initialise(true);
  gas->EnableDrift();
  gas->LoadIonMobility("IonMobility_Ar+_Ar.txt");
  gas->EnablePenningTransfer();

  // ---- 3. Associate materials ----
  unsigned int nMat = fmReal->GetNumberOfMaterials();
  for (unsigned int i = 0; i < nMat; ++i) {
    std::cout << "Material " << i << ": eps_r = "
              << fmReal->GetPermittivity(i) << "\n";
  }
  fmReal->SetMedium(0, gas);
  fmReal->PrintRange();

  // ---- 4. Weighting field: SAME mesh as fmReal, different potential solve ----
  if (kUseDynamicWeightingField) {
    std::cout << "Using DYNAMIC (time-dependent) weighting field.\n";
    fmReal->SetDynamicWeightingPotential("field_weight_dynamic.txt", "anode");
  } else {
    std::cout << "Using STATIC weighting field (prompt signal only, no delayed component).\n";
    fmReal->SetWeightingField("field_weight.txt", "anode");
  }

  fmReal->EnablePeriodicityX();
  fmReal->EnablePeriodicityY();

  // ---- 5. Sensor ----
  Sensor* sensor = new Sensor();
  sensor->AddComponent(fmReal);
  sensor->AddElectrode(fmReal, "anode");
  sensor->SetArea(-150e-3, -150e-3, -0.02, 150e-3, 150e-3, 2.0e-1);  // cm
  const double tStart = 0., tStop = 200.;    // ns
  const int nSteps = 2000;                   // prompt-signal (sensor time window) resolution -- unchanged
  sensor->SetTimeWindow(tStart, (tStop - tStart) / nSteps, nSteps);

  if (kUseDynamicWeightingField) {
    sensor->EnableDelayedSignal();  // only meaningful with a time-dependent weighting field

    // Time points at which the DELAYED signal is calculated. Deliberately
    // coarser than the nSteps=2000 prompt-signal binning -- see
    // kNumDelayedSteps comment above for why this is safe here.
    std::vector<double> delayedTimes;
    const double dtDelayed = (tStop - tStart) / kNumDelayedSteps;
    for (int i = 0; i < kNumDelayedSteps; ++i) {
      delayedTimes.push_back(tStart + dtDelayed / 2 + i * dtDelayed);
    }
    sensor->SetDelayedSignalTimes(delayedTimes);
  }

  // ---- 6. Avalanche + signal calculation ----
  AvalancheMicroscopic* avalanche = new AvalancheMicroscopic();
  avalanche->SetSensor(sensor);
  avalanche->EnableSignalCalculation();
  if (kStoreDriftLines) avalanche->EnableDriftLines();

  // ---- 6a. Sanity check: probe weighting field/potential BEFORE running ----
  {
    double wx, wy, wz, wpot;
    fmReal->WeightingField(0., 0., 0.01, wx, wy, wz, "anode");
    wpot = fmReal->WeightingPotential(0., 0., 0.01, "anode");
    std::cout << "Sanity check -- Wpot at (0,0,0.01 cm) = " << wpot
              << "  Wfield = (" << wx << ", " << wy << ", " << wz << ")\n";
    if (wpot == 0.) {
      std::cout << "WARNING: weighting potential is exactly zero here. "
                << "Check that field_weight.txt matches mesh_real.mphtxt "
                << "and that the electrode label 'anode' matches the COMSOL "
                << "boundary name used when exporting field_weight.txt.\n";
    }
  }

  // Direct check: is the delayed weighting potential actually non-zero
  // and evolving with time, independent of any plotting? Only meaningful
  // when a dynamic weighting field is actually loaded.
  if (kUseDynamicWeightingField) {
    for (double t : {0., 10., 50., 100., 150.}) {
      double dwp = fmReal->DelayedWeightingPotential(0., 0., 0.01, t, "anode");
      std::cout << "Delayed Wpot at (0,0,0.01), t=" << t << " ns: " << dwp << "\n";
    }
  }

  double ex, ey, ez, v;
  int status;
  Medium* m = nullptr;
  fmReal->ElectricField(0., 0., 0.002, ex, ey, ez, v, m, status);
  std::cout << "E field in well: (" << ex << ", " << ey << ", " << ez
            << ") V/cm,  |E| ~ " << sqrt(ex*ex+ey*ey+ez*ez) << " V/cm\n";

  // ---- 7a. Drift-line recording (only if enabled) ----
  ViewDrift* viewDrift = nullptr;
  if (kStoreDriftLines) {
    viewDrift = new ViewDrift();
    avalanche->EnablePlotting(viewDrift);
  }

  // ---- 6b. Ion drift setup ----
  AvalancheMC* driftIon = new AvalancheMC();
  driftIon->SetSensor(sensor);
  driftIon->SetDistanceSteps(kIonStepSize);
  driftIon->EnableSignalCalculation();
  if (kStoreDriftLines) {
    driftIon->EnableDriftLines();
    driftIon->EnablePlotting(viewDrift);  // reuse the SAME ViewDrift -> ions show on same plot
  }

  // ---- Helper: avalanche one electron + drift its resulting ions ----
  int neTotal = 0, niTotal = 0, nIonsDrifted = 0, nIonsFailed = 0;
  auto processElectron = [&](double x, double y, double z, double t) {
    avalanche->AvalancheElectron(x, y, z, t, 0.1, 0, 0, 0);

    for (const auto& ion : avalanche->GetIons()) {
      const auto& p0 = ion.path.front();
      bool ok = driftIon->DriftIon(p0.x, p0.y, p0.z, p0.t);
      if (ok) ++nIonsDrifted; else ++nIonsFailed;
    }

    int ne = 0, ni = 0;
    avalanche->GetAvalancheSize(ne, ni);
    neTotal += ne;
    niTotal += ni;
  };

  // ---- Collect primary electron seeds from whichever source is active.
  // Flattening into one vector (rather than looping TrackHeed clusters
  // directly) lets us know the total count up front, which is what the
  // progress bar needs. ----
  std::vector<ElectronSeed> seeds;
  if (kUseTrackHeed) {
    TrackHeed* track = new TrackHeed();
    track->SetParticle("alpha");
    track->SetKineticEnergy(1e6);  // eV -- e.g. 5.5 MeV, adjust to your source
    track->SetSensor(sensor);

    // Starting point and direction of the track [cm], [ns]
    double tx0 = 0., ty0 = 0., tz0 = 0.16, tt0 = 0.;
    double dx = 0., dy = 0., dz = -1.;   // direction vector, need not be normalized
    track->NewTrack(tx0, ty0, tz0, tt0, dx, dy, dz);

    for (const auto& cluster : track->GetClusters()) {
      for (const auto& electron : cluster.electrons) {
        seeds.push_back({electron.x, electron.y, electron.z, electron.t});
      }
    }
    std::cout << "TrackHeed generated " << seeds.size() << " primary electrons.\n";
  } else {
    std::cout << "Using " << kManualElectrons.size()
              << " manually seeded electron(s), TrackHeed skipped.\n";
    seeds = kManualElectrons;
  }

  // ---- Run the avalanche/ion-drift loop with a progress bar ----
  const size_t nSeeds = seeds.size();
  // Cap at ~200 printed updates regardless of nSeeds, so this doesn't
  // slow down large TrackHeed runs by flooding stdout every electron.
  const size_t progressEvery = std::max<size_t>(1, nSeeds / 200);
  const std::time_t tRunStart = std::time(nullptr);
  std::time_t tLastPrint = tRunStart;
  // Print at least every 30s of wall-clock time even if the electron-count
  // trigger (progressEvery) hasn't fired yet -- important here because
  // individual avalanches near the well can be expensive (Magboltz
  // rebuilding its collision-rate table repeatedly), so "every 75
  // electrons" could otherwise mean a long silent stretch with no
  // feedback at all.
  constexpr double kProgressIntervalSeconds = 30.;

  for (size_t i = 0; i < nSeeds; ++i) {
    const auto& e = seeds[i];
    processElectron(e.x, e.y, e.z, e.t);

    const bool countTrigger = (i + 1) % progressEvery == 0 || i + 1 == nSeeds;
    const bool firstElectron = (i == 0);  // instant feedback that the loop is alive
    const bool timeTrigger =
        std::difftime(std::time(nullptr), tLastPrint) >= kProgressIntervalSeconds;

    if (countTrigger || firstElectron || timeTrigger) {
      PrintProgressBar(i + 1, nSeeds, tRunStart);
      tLastPrint = std::time(nullptr);
    }
  }

  std::cout << "Total electrons: " << neTotal << "  ions: " << niTotal
            << "  drifted OK: " << nIonsDrifted << "  failed: " << nIonsFailed << "\n";

  int sizeLimit = avalanche->GetAvalancheSizeLimit();
  std::cout << "The current avalanche size limit is: " << sizeLimit << std::endl;


  // ---- 7b. 2D y-z cross section: mesh + avalanche overlaid ----
  if (kShowMeshPlot) {
    ViewFEMesh* viewMesh = new ViewFEMesh();
    viewMesh->SetComponent(fmReal);
    viewMesh->SetPlane(1, 0, 0, 0, 0, 0);   // normal (1,0,0) -> cut at x=0, shows y-z
    viewMesh->SetArea(-100e-4, -155.1e-4, 100e-4, 155.1e-4);  // y0,z0,y1,z1 (cm)
    viewMesh->SetFillMesh(true);
    viewMesh->EnableAxes();
    viewMesh->SetXaxisTitle("y [cm]");
    viewMesh->SetYaxisTitle("z [cm]");
    if (viewDrift) viewMesh->SetViewDrift(viewDrift);

    TCanvas* cMesh = new TCanvas("cMesh", "Mesh + avalanche (y-z, x=0)", 800, 800);
    viewMesh->SetCanvas(cMesh);

    viewMesh->SetColor(0, kCyan);      // gas
    viewMesh->SetColor(1, kYellow);    // kapton
    viewMesh->SetColor(2, kGray+2);    // DLC
    viewMesh->SetColor(3, kGreen+2);   // prepreg
    viewMesh->SetColor(4, kOrange+7);  // conductor (copper/cathode/anode)

    viewMesh->Plot(true);
    cMesh->Update();
  }

  // ---- 7c. Plot the induced signal: total (+ prompt + delayed if dynamic), overlaid ----
  ViewSignal* viewSignal = new ViewSignal();
  viewSignal->SetSensor(sensor);
  TCanvas* cSignal = new TCanvas("cSignal", "Induced signal on anode", 800, 600);
  //viewSignal->EnableLegend();
  viewSignal->SetCanvas(cSignal);
  // Non-empty option strings for optPrompt/optDelayed are what makes
  // ViewSignal actually draw (and legend) those components alongside
  // the total. "t"/"p"/"d" are just placeholder ROOT draw-option
  // strings -- any non-empty string works, they don't need to spell
  // anything in particular. With a static field there is no delayed
  // component to draw, so optDelayed is left empty in that case.
  if (kUseDynamicWeightingField) {
    viewSignal->PlotSignal("anode", "t", "p", "d");
  } else {
    viewSignal->PlotSignal("anode", "t", "p");
  }
  cSignal->Update();

  // ---- 7c-1. Electron-only and ion-only signal, split from the SAME sensor ----
  TGraph* grElectron = new TGraph(nSteps);
  TGraph* grIon = new TGraph(nSteps);
  for (int i = 0; i < nSteps; ++i) {
    const double t = tStart + (i + 0.5) * (tStop - tStart) / nSteps;
    grElectron->SetPoint(i, t, sensor->GetElectronSignal("anode", i));
    grIon->SetPoint(i, t, sensor->GetIonSignal("anode", i));
  }

  TCanvas* cSignalElectron = new TCanvas("cSignalElectron", "Electron-induced signal", 800, 600);
  grElectron->SetTitle("Electron-induced signal;Time [ns];Signal [fC/ns]");
  grElectron->SetLineColor(kOrange + 7);
  grElectron->SetLineWidth(2);
  grElectron->GetXaxis()->SetRangeUser(0, 2);
  grElectron->Draw("AL");
  cSignalElectron->Update();

  TCanvas* cSignalIon = new TCanvas("cSignalIon", "Ion-induced signal", 800, 600);
  grIon->SetTitle("Ion-induced signal;Time [ns];Signal [fC/ns]");
  grIon->SetLineColor(kBlue + 1);
  grIon->SetLineWidth(2);
  grIon->Draw("AL");
  cSignalIon->Update();

  // ---- 7c-2. Delayed signal on its own canvas (dynamic field only) ----
  // Built directly from Sensor::GetDelayedElectronSignal/GetDelayedIonSignal,
  // the same way grElectron/grIon are built above, so this is guaranteed to
  // show the exact same data ViewSignal's "delayed" curve is drawing.
  // NOTE: GetDelayedElectronSignal/GetDelayedIonSignal are indexed against
  // the PROMPT (nSteps) binning, not kNumDelayedSteps -- Garfield internally
  // maps the coarser delayedTimes grid back onto that binning for you, so
  // this loop is unchanged even though the underlying calculation is coarser.
  // With a static field there's no delayed component at all, so this
  // whole block (and the diagnostic sum below) is skipped.
  if (kUseDynamicWeightingField) {
    TGraph* grDelayed = new TGraph(nSteps);
    for (int i = 0; i < nSteps; ++i) {
      const double t = tStart + (i + 0.5) * (tStop - tStart) / nSteps;
      const double de = sensor->GetDelayedElectronSignal("anode", i);
      const double di = sensor->GetDelayedIonSignal("anode", i);
      grDelayed->SetPoint(i, t, de + di);
    }

    TCanvas* cSignalDelayed = new TCanvas("cSignalDelayed", "Delayed (resistive) signal", 800, 600);
    grDelayed->SetTitle("Delayed signal;Time [ns];Signal [fC/ns]");
    grDelayed->SetLineColor(kGreen + 2);
    grDelayed->SetLineWidth(2);
    grDelayed->Draw("AL");
    cSignalDelayed->Update();
  }

  // ---- 7d. Integrated (cumulative) charge on the anode vs. time ----
  // sensor->GetSignal(...) returns the induced *current* in each time bin
  // [fC/ns]; multiplying by the bin width and summing gives the running
  // total induced charge [fC]. This is a simple rectangle-rule integral,
  // which is fine here since the bins are uniform (dt = (tStop-tStart)/nSteps).
  // Note: with kUseDynamicWeightingField == true, GetSignal already
  // includes the delayed contribution (confirmed earlier), so this total
  // is prompt+delayed in that case, and prompt-only when using the
  // static field.
  const double dt = (tStop - tStart) / nSteps;
  TGraph* grCharge = new TGraph(nSteps);
  double runningCharge = 0.;
  for (int i = 0; i < nSteps; ++i) {
    const double t = tStart + (i + 0.5) * dt;
    runningCharge += sensor->GetSignal("anode", i) * dt;
    grCharge->SetPoint(i, t, runningCharge);
  }
  const double totalCharge = runningCharge;  // charge at the end of the time window
  std::cout << "Total integrated charge on anode: " << totalCharge << " fC\n";

  TCanvas* cCharge = new TCanvas("cCharge", "Integrated charge on anode", 800, 600);
  grCharge->SetTitle("Integrated charge on anode;Time [ns];Charge [fC]");
  grCharge->SetLineColor(kBlack);
  grCharge->SetLineWidth(2);
  grCharge->Draw("AL");
  cCharge->Update();

  // ---- 7e. Electric field plot (z-x cross section, y=0) ----
  ViewField* viewField = new ViewField();
  viewField->SetComponent(fmReal);
  viewField->SetPlane(0, -1, 0, 0, 0, 0);
  viewField->SetArea(-140e-4, -200.1e-5, 140e-4, 800.1e-4);

  TCanvas* cField = new TCanvas("cField", "Electric field |E| (z-x, y=0)", 800, 800);
  viewField->SetCanvas(cField);
  viewField->PlotContour("v");
  cField->Update();

  // ---- 7f. Weighting potential plot ----
  ViewField* viewWeight = new ViewField();
  viewWeight->SetComponent(fmReal);
  viewWeight->SetPlane(0, -1, 0, 0, 0, 0);
  viewWeight->SetArea(-140e-4, -200.1e-5, 140e-4, 800.1e-4);

  TCanvas* cWeight = new TCanvas("cWeight", "Weighting potential (z-x, y=0)", 800, 800);
  viewWeight->SetCanvas(cWeight);
  viewWeight->PlotContourWeightingField("anode", "v");
  cWeight->Update();

  // ---- Delayed-signal summary diagnostic (dynamic field only) ----
  if (kUseDynamicWeightingField) {
    double delayedTotal = 0.;
    int nNonZeroDelayed = 0;
    for (int i = 0; i < nSteps; ++i) {
      const double de = sensor->GetDelayedElectronSignal("anode", i);
      const double di = sensor->GetDelayedIonSignal("anode", i);
      delayedTotal += (de + di);
      if (de != 0. || di != 0.) ++nNonZeroDelayed;
    }
    std::cout << "Delayed signal: nonzero bins = " << nNonZeroDelayed
              << " / " << nSteps
              << ", summed delayed contribution = " << delayedTotal << "\n";
  }

  app.Run(kTRUE);
  return 0;
}