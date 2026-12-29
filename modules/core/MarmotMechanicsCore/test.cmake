# add current directory to the source for the tests
SET(CURR_TEST_SOURCE_DIR "${CMAKE_CURRENT_LIST_DIR}/test")

# Tests for HaighWestergaard
add_marmot_test("TestHaighWestergaard" "${CURR_TEST_SOURCE_DIR}/TestHaighWestergaard.cpp")

# Tests for MarmotElasticity
add_marmot_test("TestMarmotElasticity" "${CURR_TEST_SOURCE_DIR}/TestMarmotElasticity.cpp")

# Tests for MarmotKelvinChain
add_marmot_test("TestMarmotKelvinChain" "${CURR_TEST_SOURCE_DIR}/TestMarmotKelvinChain.cpp")

# Tests for MarmotWiechert
add_marmot_test("TestMarmotWiechert" "${CURR_TEST_SOURCE_DIR}/TestMarmotWiechert.cpp")

# Tests for MarmotKinematics
add_marmot_test("TestMarmotKinematics" "${CURR_TEST_SOURCE_DIR}/TestMarmotKinematics.cpp")

# Tests for MarmotLowerDimensionalStress
add_marmot_test("TestMarmotLowerDimensionalStress" "${CURR_TEST_SOURCE_DIR}/TestMarmotLowerDimensionalStress.cpp")

# Tests for MarmotLocalization
add_marmot_test("TestMarmotLocalization" "${CURR_TEST_SOURCE_DIR}/TestMarmotLocalization.cpp" REQUIRES VonMises)

# Tests for MarmotPronySeries
add_marmot_test("TestMarmotPronySeries" "${CURR_TEST_SOURCE_DIR}/TestMarmotPronySeries.cpp")

# Tests for MarmotStateVarVectorManager
add_marmot_test("TestMarmotStateVarVectorManager" "${CURR_TEST_SOURCE_DIR}/TestMarmotStateVarVectorManager.cpp")

# Tests for MarmotViscoelasticity
add_marmot_test("TestMarmotViscoelasticity" "${CURR_TEST_SOURCE_DIR}/TestMarmotViscoelasticity.cpp")

# Tests for MarmotVoigt
add_marmot_test("TestMarmotVoigt" "${CURR_TEST_SOURCE_DIR}/TestMarmotVoigt.cpp")

# Tests for MenetreyWillam
add_marmot_test("TestMenetreyWillam" "${CURR_TEST_SOURCE_DIR}/TestMenetreyWillam.cpp")

# Tests for YieldSurfaceCombinatioNmanager
add_marmot_test("TestYieldSurfaceCombinationManager" "${CURR_TEST_SOURCE_DIR}/TestYieldSurfaceCombinationManager.cpp")

# Tests for the Perez-Foguet substeppers (the explicit Mark II one shares the class name of the implicit one)
add_marmot_test("TestPerezFougetSubstepper" "${CURR_TEST_SOURCE_DIR}/TestPerezFougetSubstepper.cpp")
add_marmot_test("TestPerezFougetSubstepperExplicit" "${CURR_TEST_SOURCE_DIR}/TestPerezFougetSubstepperExplicit.cpp")

# Tests for the substeppers with error estimation
add_marmot_test("TestAdaptiveSubstepper" "${CURR_TEST_SOURCE_DIR}/TestAdaptiveSubstepper.cpp")

# Tests for NewmarkBetaIntegrator
add_marmot_test("TestNewmarkBetaIntegrator" "${CURR_TEST_SOURCE_DIR}/TestNewmarkBetaIntegrator.cpp")

# Tests for MarmotGeostaticStress
add_marmot_test("TestMarmotGeostaticStress" "${CURR_TEST_SOURCE_DIR}/TestMarmotGeostaticStress.cpp")

# Tests for MarmotMaterialHypoElastic
add_marmot_test("TestMarmotMaterialHypoElastic" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialHypoElastic.cpp")

# Tests for MarmotMaterialHypoElasticFactory
add_marmot_test("TestMarmotMaterialHypoElasticFactory" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialHypoElasticFactory.cpp" REQUIRES LinearElastic)

# Tests for MarmotMaterialPointSolverHypoElastic
add_marmot_test("TestMarmotMaterialPointSolverHypoElastic" "${CURR_TEST_SOURCE_DIR}/TestMarmotMaterialPointSolverHypoElastic.cpp" REQUIRES LinearElastic VonMises)

# Tests for MarmotTesting
add_marmot_test("TestMarmotTesting" "${CURR_TEST_SOURCE_DIR}/TestMarmotTesting.cpp" REQUIRES LinearElastic)

# Tests for MarmotInterfaceMaterialHypoElastic
add_marmot_test("TestMarmotInterfaceMaterialHypoElastic" "${CURR_TEST_SOURCE_DIR}/TestMarmotInterfaceMaterialHypoElastic.cpp" REQUIRES LinearElastic VonMises LinearViscoelasticPowerLaw LinearViscoElasticWiechert)

# Tests for EquilibratedInterfaceMaterialHypoElastic
add_marmot_test("TestMarmotEquilibratedInterfaceMaterialHypoElastic" "${CURR_TEST_SOURCE_DIR}/TestMarmotEquilibratedInterfaceMaterialHypoElastic.cpp" REQUIRES LinearElastic VonMises LinearViscoElasticWiechert)

# Tests for StabilizedPressureInterfaceMaterialHypoElastic
add_marmot_test("TestMarmotStabilizedPressureInterfaceMaterialHypoElastic" "${CURR_TEST_SOURCE_DIR}/TestMarmotStabilizedPressureInterfaceMaterialHypoElastic.cpp" REQUIRES LinearElastic VonMises)

# Tests for MarmotMicroplane
add_marmot_test("TestMarmotMicroplane" "${CURR_TEST_SOURCE_DIR}/TestMarmotMicroplane.cpp")

# Tests for the reduced stress states (MarmotLowerDimensionalStress)
add_marmot_test("TestMarmotReducedStress" "${CURR_TEST_SOURCE_DIR}/TestMarmotReducedStress.cpp" REQUIRES LinearElastic VonMises RankineSofteningPlasticity)
