# add current directory to the source for the tests
SET(CURR_TEST_SOURCE_DIR "${CMAKE_CURRENT_LIST_DIR}/test")

# Tests for MarmotPhaseFieldEnergyDegradation
add_marmot_test("TestMarmotPhaseFieldEnergyDegradation" "${CURR_TEST_SOURCE_DIR}/TestMarmotPhaseFieldEnergyDegradation.cpp")

# Tests for MarmotDecreasingInteractions
add_marmot_test("TestMarmotDecreasingInteractions" "${CURR_TEST_SOURCE_DIR}/TestMarmotDecreasingInteractions.cpp")

# Tests for MarmotMaterialGeneralGradientEnhancedHypoElastic
add_marmot_test("TestMarmotMaterialGeneralGradientEnhancedHypoElastic" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialGeneralGradientEnhancedHypoElastic.cpp")

# Tests for MarmotMaterialGeneralGradientEnhancedHypoElasticFactory
add_marmot_test("TestMarmotMaterialGeneralGradientEnhancedHypoElasticFactory" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialGeneralGradientEnhancedHypoElasticFactory.cpp" REQUIRES AT2PhaseField)

# Tests for MarmotTestingGradientEnhanced
add_marmot_test("TestMarmotTestingGradientEnhanced" "${CURR_TEST_SOURCE_DIR}/TestMarmotTestingGradientEnhanced.cpp")
