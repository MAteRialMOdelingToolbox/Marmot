# add current directory to the source for the tests
SET(CURR_TEST_SOURCE_DIR "${CMAKE_CURRENT_LIST_DIR}/test")

# Tests for MarmotDeformationMeasures
add_marmot_test("TestMarmotDeformationMeasures" "${CURR_TEST_SOURCE_DIR}/TestMarmotDeformationMeasures.cpp")

# Tests for MarmotEnergyDensityFunctions
add_marmot_test("TestMarmotEnergyDensityFunctions" "${CURR_TEST_SOURCE_DIR}/TestMarmotEnergyDensityFunctions.cpp")

# Tests for MarmotFiniteStrainPlasticity
add_marmot_test("TestMarmotFiniteStrainPlasticity" "${CURR_TEST_SOURCE_DIR}/TestMarmotFiniteStrainPlasticity.cpp")

# Tests for MarmotStressMeasures
add_marmot_test("TestMarmotStressMeasures" "${CURR_TEST_SOURCE_DIR}/TestMarmotStressMeasures.cpp")

# Tests for MarmotFiniteStrainViscoelasticity
add_marmot_test("TestMarmotFiniteStrainViscoelasticity" "${CURR_TEST_SOURCE_DIR}/TestMarmotFiniteStrainViscoelasticity.cpp")

# Tests for the Hughes-Winget small-strain wrapper
add_marmot_test("TestMarmotMaterialHughesWinget" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialHughesWinget.cpp")

# Tests for MarmotMaterialFiniteStrainFactory
add_marmot_test("TestMarmotMaterialFiniteStrainFactory" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialFiniteStrainFactory.cpp" REQUIRES CompressibleHyperelasticity)

# Tests for MarmotMaterialFiniteStrain
add_marmot_test("TestMarmotMaterialFiniteStrain" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialFiniteStrain.cpp")

# Tests for MarmotMaterialPointSolverFiniteStrain
add_marmot_test("TestMarmotMaterialPointSolverFiniteStrain" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialPointSolverFiniteStrain.cpp" REQUIRES CompressibleHyperelasticity FiniteStrainJ2Plasticity)

# Tests for the gradient-enhanced Hughes-Winget small-strain wrapper
add_marmot_test("TestMarmotMaterialGradientEnhancedHughesWinget" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialGradientEnhancedHughesWinget.cpp")

# Tests for the uniaxial stress reduction of MaterialFiniteStrain
add_marmot_test("TestMarmotMaterialFiniteStrainUniaxialStress" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialFiniteStrainUniaxialStress.cpp" REQUIRES CompressibleHyperelasticity FiniteStrainJ2Plasticity)

# Tests for MarmotTestingFiniteStrain
add_marmot_test("TestMarmotTestingFiniteStrain" "${CURR_TEST_SOURCE_DIR}/TestMarmotTestingFiniteStrain.cpp")
