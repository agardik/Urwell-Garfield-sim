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
#include "Garfield/ViewFEMesh.hh"

#include "TApplication.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TGraph.h"  
#include "TAxis.h"


using namespace Garfield;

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
  gas->LoadIonMobility("IonMobility_Ar+_Ar.txt");  //

  // ---- 3. Associate materials ----
  unsigned int nMat = fmReal->GetNumberOfMaterials();
  for (unsigned int i = 0; i < nMat; ++i) {
    std::cout << "Material " << i << ": eps_r = "
              << fmReal->GetPermittivity(i) << "\n";
  }
  fmReal->SetMedium(0, gas);
  fmReal->PrintRange();

  // ---- 4. Weighting field: SAME mesh as fmReal, different potential solve ----

  fmReal->SetWeightingField("field_weight.txt", "anode");

  fmReal->EnablePeriodicityX();
  fmReal->EnablePeriodicityY();

  // ---- 5. Sensor ----
  Sensor* sensor = new Sensor();
  sensor->AddComponent(fmReal);
  sensor->AddElectrode(fmReal, "anode");   // same component now, not fmWeight
  sensor->SetArea(-150e-4, -150e-4, -0.02, 150e-4, 150e-4, 2.0e-1);  // cm
  const double tStart = 0., tStop = 200.;    // ns
  const int nSteps = 2000;
  sensor->SetTimeWindow(tStart, (tStop - tStart) / nSteps, nSteps);

  // ---- 6. Enable signal calculation + drift-line storage ----
  AvalancheMicroscopic* avalanche = new AvalancheMicroscopic();
  avalanche->SetSensor(sensor);
  avalanche->EnableSignalCalculation();
  avalanche->EnableDriftLines();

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

  // ---- 7a. Attach drift-line recording ----
  ViewDrift* viewDrift = new ViewDrift();
  avalanche->EnablePlotting(viewDrift);

  // ---- 6b. Ion drift setup ----
  AvalancheMC* driftIon = new AvalancheMC();
  driftIon->SetSensor(sensor);
  driftIon->SetDistanceSteps(2.e-4);   // cm, step size for ion drift-line integration
  driftIon->EnableSignalCalculation();
  driftIon->EnableDriftLines();  
  driftIon->EnablePlotting(viewDrift); // reuse the SAME ViewDrift -> ions show on same plot

  // ---- Multiple primary electrons ----
  // Example: several starting positions (could be a track, a cluster, etc.)
  std::vector<std::array<double, 3>> startPositions = {
    {0.0,     0.0,    0.01},
    {0.0,     0.005,  0.01},
    {0.0,    -0.005,  0.01},
    {0.005,   0.0,    0.01},
    {-0.005,  0.0,    0.01},
    
    // First ring (0.005 cm radius)
    {0.005,   0.005,  0.01},
    {0.005,  -0.005,  0.01},
    {-0.005,  0.005,  0.01},
    {-0.005, -0.005,  0.01},
    {0.0,     0.01,   0.01},
    {0.0,    -0.01,   0.01},
    {0.01,    0.0,    0.01},
    {-0.01,   0.0,    0.01},
    // add as many as you like
  };

  int neTotal = 0, niTotal = 0, nIonsDrifted = 0, nIonsFailed = 0;

  for (const auto& pos : startPositions) {
    double x0 = pos[0], y0 = pos[1], z0 = pos[2], t0 = 0.;
    double e0 = 0.1;  // eV

    avalanche->AvalancheElectron(x0, y0, z0, t0, e0, 0, 0, 0);

    // Harvest and drift THIS avalanche's ions right away,
    // before the next AvalancheElectron() call clears the buffer.
    for (const auto& ion : avalanche->GetIons()) {
      const auto& startPoint = ion.path.front();
      bool ok = driftIon->DriftIon(startPoint.x, startPoint.y, startPoint.z, startPoint.t);
      if (ok) ++nIonsDrifted; else ++nIonsFailed;
    }

    int ne = 0, ni = 0;
    avalanche->GetAvalancheSize(ne, ni);
    neTotal += ne;
    niTotal += ni;
  }
  
  std::cout << "Total electrons: " << neTotal << "   Total ions: " << niTotal << "\n";
  std::cout << "Ions drifted OK: " << nIonsDrifted << "   Failed: " << nIonsFailed << "\n";

  // ---- 7b. 2D y-z cross section: mesh + avalanche overlaid ----
  ViewFEMesh* viewMesh = new ViewFEMesh();
  viewMesh->SetComponent(fmReal);
  viewMesh->SetPlane(1, 0, 0, 0, 0, 0);   // normal (1,0,0) -> cut at x=0, shows y-z
  viewMesh->SetArea(-100e-4, -155.1e-4, 100e-4, 155.1e-4);  // y0,z0,y1,z1 (cm)
  viewMesh->SetFillMesh(true);
  viewMesh->EnableAxes();
  viewMesh->SetXaxisTitle("y [cm]");
  viewMesh->SetYaxisTitle("z [cm]");
  viewMesh->SetViewDrift(viewDrift);

  TCanvas* cMesh = new TCanvas("cMesh", "Mesh + avalanche (y-z, x=0)", 800, 800);
  viewMesh->SetCanvas(cMesh);

  viewMesh->SetFillMesh(true);
  viewMesh->SetColor(0, kCyan);      // gas
  viewMesh->SetColor(1, kYellow);    // kapton
  viewMesh->SetColor(2, kGray+2);    // DLC
  viewMesh->SetColor(3, kGreen+2);   // prepreg
  viewMesh->SetColor(4, kOrange+7);  // conductor (copper/cathode/anode)

  viewMesh->Plot(true);
  cMesh->Update();

  // ---- 7c. Plot the induced signal ----
  ViewSignal* viewSignal = new ViewSignal();
  viewSignal->SetSensor(sensor);
  TCanvas* cSignal = new TCanvas("cSignal", "Induced signal on anode", 800, 600);
  viewSignal->SetCanvas(cSignal);
  viewSignal->PlotSignal("anode");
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

  // // ---- 7d. Dump raw signal values to stdout ----
  // for (int i = 0; i < nSteps; ++i) {
  //   const double t = tStart + i * (tStop - tStart) / nSteps;
  //   const double sig = sensor->GetSignal("anode", i);
  //   if (sig != 0.0) {
  //     std::cout << t << "  " << sig << "\n";
  //   }
  // }

  // ---- 7e. Electric field plot (z-x cross section, y=0) ----
  ViewField* viewField = new ViewField();
  viewField->SetComponent(fmReal);
  viewField->SetPlane(0, -1, 0, 0, 0, 0);
  viewField->SetArea(-140e-4, -200.1e-5, 140e-4, 800.1e-4);

  TCanvas* cField = new TCanvas("cField", "Electric field |E| (z-x, y=0)", 800, 800);
  viewField->SetCanvas(cField);
  viewField->PlotContour("v");
  cField->Update();

  // ---- 7f. Weighting potential plot (same component as real field now) ----
  ViewField* viewWeight = new ViewField();
  viewWeight->SetComponent(fmReal);
  viewWeight->SetPlane(0, -1, 0, 0, 0, 0);
  viewWeight->SetArea(-140e-4, -200.1e-5, 140e-4, 800.1e-4);

  TCanvas* cWeight = new TCanvas("cWeight", "Weighting potential (z-x, y=0)", 800, 800);
  viewWeight->SetCanvas(cWeight);
  viewWeight->PlotContourWeightingField("anode", "v");
  cWeight->Update();

  app.Run(kTRUE);
  return 0;
}