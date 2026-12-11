#[[
Copyright (c) 2020-2024 Key4hep-Project.

This file is part of Key4hep.
See https://key4hep.github.io/key4hep-doc/ for further info.

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
]]

file(GLOB _plugin_sources src/components/*.cpp)

add_library(TauClassification SHARED src/GenTauUtils.cpp src/KinematicUtils.cpp src/RecoTauUtils.cpp)

find_package(ROOT REQUIRED COMPONENTS GenVector)   
target_link_libraries(TauClassification PUBLIC EDM4HEP::edm4hep ROOT::GenVector)

target_include_directories(TauClassification PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)


# Polarisation analysis (no Gaudi dependency): physics, selection, templates, fit, optimisation
file(GLOB _pol_sources src/pol/*.cpp)
add_library(PolAnalysis SHARED ${_pol_sources})
find_package(ROOT REQUIRED COMPONENTS Physics MathCore Minuit Minuit2 Tree RIO Hist Imt)
find_package(yaml-cpp REQUIRED)
find_package(Eigen3 REQUIRED)
target_link_libraries(PolAnalysis PUBLIC ROOT::Physics ROOT::MathCore ROOT::Minuit ROOT::Minuit2 ROOT::Tree ROOT::RIO ROOT::Hist
                                         yaml-cpp::yaml-cpp Eigen3::Eigen)
target_include_directories(PolAnalysis PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
install(TARGETS PolAnalysis
  EXPORT ${CMAKE_PROJECT_NAME}Targets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)

# Sample-level executables of the polarisation analysis
foreach(_app polFit polOptimize)
  add_executable(${_app} apps/${_app}.cpp)
  target_link_libraries(${_app} PRIVATE PolAnalysis ROOT::Imt)
  install(TARGETS ${_app} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endforeach()


# podio <-> EventData of the polarisation analysis (PolTau / PolEvent), no Gaudi dependency
find_package(podio REQUIRED)
add_library(PolPodio SHARED src/podio/PodioConvert.cpp src/podio/PodioSource.cpp)
target_link_libraries(PolPodio PUBLIC PolAnalysis TauTool::TauTool TauTool::TauToolDict EDM4HEP::edm4hep podio::podioRootIO)
install(TARGETS PolPodio
  EXPORT ${CMAKE_PROJECT_NAME}Targets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
foreach(_app polImportMDecsTree polCheckImport polTemplates)
  add_executable(${_app} apps/${_app}.cpp)
  target_link_libraries(${_app} PRIVATE PolPodio ROOT::Imt)
  install(TARGETS ${_app} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endforeach()

gaudi_add_module(k4TauAnalysisPlugins
                 SOURCES ${_plugin_sources}
                 LINK Gaudi::GaudiKernel
                      k4FWCore::k4FWCore
                      EDM4HEP::edm4hep
                      TauTool::TauTool
                      TauTool::TauToolDict
                      TauClassification
                      PolPodio
                      )

install(TARGETS k4TauAnalysisPlugins
  EXPORT ${CMAKE_PROJECT_NAME}Targets
  RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT bin
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}" COMPONENT shlib
  PUBLIC_HEADER DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/${CMAKE_PROJECT_NAME}"
  COMPONENT dev)

install(TARGETS TauClassification
  EXPORT ${CMAKE_PROJECT_NAME}Targets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})