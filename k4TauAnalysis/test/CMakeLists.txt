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
add_test(NAME CreateExampleEventData
               WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
               COMMAND k4run k4TauAnalysis/options/createExampleEventData.py)

add_test(NAME ReadExampleEventData
               WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
               COMMAND k4run k4TauAnalysis/options/readExampleEventData.py)
set_property(TEST ReadExampleEventData APPEND PROPERTY DEPENDS CreateExampleEventData)

add_test(NAME GenTauClassifier
         WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
         COMMAND k4run k4TauAnalysis/options/runGenTauClassifier.py)

         # For LD_LIBRARY_PATH
         # ${PROJECT_BINARY_DIR}                                         # The files <plugins>.components and <plugins>.confdb are here
# ${PROJECT_BINARY_DIR}/${PROJECT_NAME}                         # The plugins (.so) are here
# ${CMAKE_CURRENT_BINARY_DIR}                                   # The tests (.so) are here if there are algorithms in the tests
# ${CMAKE_CURRENT_BINARY_DIR}/genConfDir/${CURRENT_DIR_NAME}    # The files <test>.components and <test>.confdb are here
# For PYTHONPATH
# ${PROJECT_BINARY_DIR}/${PROJECT_NAME}/genConfDir              # The genConfDir of the plugins
# ${CMAKE_CURRENT_BINARY_DIR}/genConfDir                        # The genConfDir of the tests if there are algorithms in the tests

# If the package also includes python code to be imported in a module with the same as the package name,
# then the Python files have to be copied in the build directory to
# ${PROJECT_BINARY_DIR}/${PROJECT_NAME}/genConfDir
# after genConfDir has been populated by Gaudi
# See, for example:
# https://github.com/key4hep/k4FWCore/blob/42497b71c23425a3a26648f30a1285a499dcda28/test/k4FWCoreTest/CMakeLists.txt#L71

get_filename_component(CURRENT_DIR_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)

set(test_environment "\
LD_LIBRARY_PATH=\
${PROJECT_BINARY_DIR}:\
${PROJECT_BINARY_DIR}/${PROJECT_NAME}:\
${CMAKE_CURRENT_BINARY_DIR}:\
${CMAKE_CURRENT_BINARY_DIR}/genConfDir/${CURRENT_DIR_NAME}:\
$ENV{LD_LIBRARY_PATH};\
\
GAUDI_PLUGIN_PATH=\
${PROJECT_BINARY_DIR}:\
${PROJECT_BINARY_DIR}/${PROJECT_NAME}:\
${CMAKE_CURRENT_BINARY_DIR}:\
${CMAKE_CURRENT_BINARY_DIR}/genConfDir/${CURRENT_DIR_NAME}:\
$ENV{GAUDI_PLUGIN_PATH}:\
$ENV{LD_LIBRARY_PATH};\
\
PYTHONPATH=\
${PROJECT_BINARY_DIR}/${PROJECT_NAME}/genConfDir:\
${CMAKE_CURRENT_BINARY_DIR}/genConfDir:\
$ENV{PYTHONPATH};\
"
)
add_executable(testVisibleDecayMode testVisibleDecayMode.cpp)
target_link_libraries(testVisibleDecayMode PRIVATE TauClassification)
add_test(NAME VisibleDecayMode COMMAND testVisibleDecayMode)

add_executable(testIsFinalTau testIsFinalTau.cpp)
target_link_libraries(testIsFinalTau PRIVATE TauClassification)
add_test(NAME IsFinalTau COMMAND testIsFinalTau)

add_executable(testDeltaRThetaPhi testDeltaRThetaPhi.cpp)
target_link_libraries(testDeltaRThetaPhi PRIVATE TauClassification)
add_test(NAME DeltaRThetaPhi COMMAND testDeltaRThetaPhi)

add_executable(testGetDecayProducts testGetDecayProducts.cpp)
target_link_libraries(testGetDecayProducts PRIVATE TauClassification)
add_test(NAME GetDecayProducts COMMAND testGetDecayProducts)

add_executable(testIsExtraNeutral testIsExtraNeutral.cpp)
target_link_libraries(testIsExtraNeutral PRIVATE TauClassification)
add_test(NAME IsExtraNeutral COMMAND testIsExtraNeutral)

add_executable(testTrueMode testTrueMode.cpp)
target_link_libraries(testTrueMode PRIVATE TauClassification)
add_test(NAME TrueMode COMMAND testTrueMode)

add_executable(testPhotonOrigin testPhotonOrigin.cpp)
target_link_libraries(testPhotonOrigin PRIVATE TauClassification)
add_test(NAME PhotonOrigin COMMAND testPhotonOrigin)

add_executable(testTauOrigin testTauOrigin.cpp)
target_link_libraries(testTauOrigin PRIVATE TauClassification)
add_test(NAME TauOrigin COMMAND testTauOrigin)

add_executable(testToPi0DecayMode testToPi0DecayMode.cpp)
target_link_libraries(testToPi0DecayMode PRIVATE TauClassification)
add_test(NAME ToPi0DecayMode COMMAND testToPi0DecayMode)

add_executable(testPhotonDecayMode testPhotonDecayMode.cpp)
target_link_libraries(testPhotonDecayMode PRIVATE TauClassification)
add_test(NAME PhotonDecayMode COMMAND testPhotonDecayMode)

add_executable(testBuildTauFromPion testBuildTauFromPion.cpp)
target_link_libraries(testBuildTauFromPion PRIVATE TauClassification)
add_test(NAME BuildTauFromPion COMMAND testBuildTauFromPion)

add_executable(testSeedsAndDuplicates testSeedsAndDuplicates.cpp)
target_link_libraries(testSeedsAndDuplicates PRIVATE TauClassification)
add_test(NAME SeedsAndDuplicates COMMAND testSeedsAndDuplicates)

get_property(test_names DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY TESTS)
set_tests_properties(${test_names} PROPERTIES ENVIRONMENT "${test_environment}")

# Polarisation analysis: validation against ../TausFCCee. Reference tables are generated by
# validation/reference/*.py into validation/refdata/; without them the tests are skipped (77).
set(POL_REFDATA ${PROJECT_SOURCE_DIR}/../validation/refdata)
add_executable(testPolPhysics testPolPhysics.cpp)
target_link_libraries(testPolPhysics PRIVATE PolAnalysis)
add_test(NAME PolPhysics COMMAND testPolPhysics ${POL_REFDATA}/physics_table.csv)
set_tests_properties(PolPhysics PROPERTIES SKIP_RETURN_CODE 77)
add_executable(testPolFit testPolFit.cpp)
target_link_libraries(testPolFit PRIVATE PolAnalysis)
add_test(NAME PolFit COMMAND testPolFit
         /nfs/cms/arqolmo/TausFCCee/Results/RhoAnalysis/ClosedWP_CLD/rho_lep/fit/BINED_MDecs_rho_lep_corr_rho_only.root)
set_tests_properties(PolFit PROPERTIES SKIP_RETURN_CODE 77)
add_executable(testPolOptimize testPolOptimize.cpp)
target_link_libraries(testPolOptimize PRIVATE PolAnalysis)
add_test(NAME PolOptimize COMMAND testPolOptimize)
add_test(NAME PolPodio COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/testPolPodio.sh ${PROJECT_BINARY_DIR}/${PROJECT_NAME} ${PROJECT_SOURCE_DIR}/..)
set_tests_properties(PolPodio PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT "${test_environment}")
add_test(NAME PolVariations COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/testPolVariations.sh ${PROJECT_SOURCE_DIR}/.. ${PROJECT_BINARY_DIR}/${PROJECT_NAME})
set_tests_properties(PolVariations PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT "${test_environment}")
