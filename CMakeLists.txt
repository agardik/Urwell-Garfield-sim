cmake_minimum_required(VERSION 3.9)
project(urwell_sim)

find_package(Garfield REQUIRED)

add_executable(urwell_sim urwell_sim.cc)
target_link_libraries(urwell_sim Garfield::Garfield)