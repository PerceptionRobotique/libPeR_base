# Builds the headless paper check (docker/demo/paper_conversions.cpp) against an installed libPeR.
cmake_minimum_required(VERSION 3.10)
project(per-paper-conversions CXX)

find_package(PER REQUIRED per_core per_io)

per_add_target(paper_conversions.cpp)
