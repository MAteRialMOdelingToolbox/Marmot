# add current directory to the source for the tests
SET(CURR_TEST_SOURCE_DIR "${CMAKE_CURRENT_LIST_DIR}/test")

# Tests for InterfaceFiniteElement
add_marmot_test("TestInterfaceFiniteElement" "${CURR_TEST_SOURCE_DIR}/TestInterfaceFiniteElement.cpp")

# Tests for EquilibratedInterfaceFiniteElement
add_marmot_test("TestEquilibratedInterfaceFiniteElement" "${CURR_TEST_SOURCE_DIR}/TestEquilibratedInterfaceFiniteElement.cpp" REQUIRES LinearElastic VonMises)

# Tests for StabilizedPressureInterfaceFiniteElement
add_marmot_test("TestStabilizedPressureInterfaceFiniteElement" "${CURR_TEST_SOURCE_DIR}/TestStabilizedPressureInterfaceFiniteElement.cpp" REQUIRES LinearElastic VonMises)

# Tests for the plane strain history of the 2D InterfaceFiniteElement
add_marmot_test("TestILine2PlaneStrainHistory" "${CURR_TEST_SOURCE_DIR}/TestILine2PlaneStrainHistory.cpp" REQUIRES VonMises)
