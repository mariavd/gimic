# at most 4 OpenMP threads per run, unless OMP_NUM_THREADS is set
set_property(DIRECTORY APPEND PROPERTY
  TEST_INCLUDE_FILES ${CMAKE_CURRENT_SOURCE_DIR}/default-threads.cmake)

function(gimic_test _name)
  add_test(
    NAME
      ${_name}
    COMMAND
      ./test --binary-dir=${PROJECT_BINARY_DIR}/bin
             --work-dir=${PROJECT_BINARY_DIR}/test/${_name}
             --verbose
    WORKING_DIRECTORY
      ${PROJECT_SOURCE_DIR}/test/${_name}
    )
endfunction()


# Run a case with several OpenMP thread counts; pointwise output must be
# bitwise identical, integrals must agree to 1e-10. See test/threads/test.
function(gimic_thread_test _name _case _threads)
  add_test(
    NAME
      threads/${_name}
    COMMAND
      ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/threads/test
             --binary-dir=${PROJECT_BINARY_DIR}/bin
             --work-dir=${PROJECT_BINARY_DIR}/test/threads/${_name}
             --case=${PROJECT_SOURCE_DIR}/test/${_case}
             --threads=${_threads}
    )
endfunction()

gimic_test(benzene/integration-gauss)
gimic_test(benzene/integration-lobatto)
gimic_test(benzene/vectors)
gimic_test(benzene/2d)
gimic_test(benzene/3d)
gimic_test(benzene/keyword-magnet)
gimic_test(benzene/3d-keyword-magnet)
gimic_test(benzene/2d-keyword-magnet)
gimic_test(benzene/keyword-spacing)
gimic_test(benzene/keyword-rotation)
gimic_test(benzene/keyword-rotation_origin)
gimic_test(benzene/keyword-radius)
gimic_test(benzene/int-jmod-radius)
gimic_test(benzene/int-jmod-radius-excluded)
gimic_test(benzene/int-grid-bond-even)
gimic_test(benzene/int-grid-std-gauss)
gimic_test(benzene/profile)
gimic_test(benzene/profile-orientation)
gimic_test(benzene/profile-default-fixpoint)

# the gimic-prepare command end to end (needs the gimic launcher and python3)
add_test(
  NAME prepare-tool
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/prepare-tool/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/prepare-tool
  )
gimic_test(benzene/profile-squares)
gimic_test(benzene/vortex)
# calc=vortex and gimic-prepare --origin on thiophene; see test/vortex/test
add_test(
  NAME vortex
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/vortex/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/vortex
  )
# calc=streamfunction on benzene and in a finite field; see
# test/streamfunction/test
add_test(
  NAME streamfunction
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/streamfunction/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/streamfunction
  )
# calc=stagnation on benzene and thiophene; see test/stagnation/test
add_test(
  NAME stagnation
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/stagnation/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/stagnation
  )
gimic_test(benzene/int-cdens)
gimic_test(benzene/diamag-off)
gimic_test(benzene/paramag-off)
gimic_test(benzene/giao-test)
gimic_test(c4h4/integration)
gimic_test(c4h4/read-grid)
gimic_test(open-shell/3d)
gimic_test(open-shell/integration)
gimic_test(benzene/skip-jmod-integration)
gimic_test(benzene/magnetizability)
gimic_test(benzene/anapole)
gimic_test(benzene/tropicity-cdens)
gimic_test(benzene/tropicity-capture)
gimic_test(benzene/tropicity-integration)
gimic_test(cot/tropicity-integration)
gimic_test(benzene/divj)
gimic_test(benzene/vorticity)
gimic_test(benzene/lorentz)
gimic_test(benzene/dial)
gimic_test(benzene/lorentz-cp)
gimic_test(c4h4/lorentz-file)
gimic_test(c4h4/dial-file)
gimic_test(c4h4/divj-file)
gimic_test(open-shell/divj)
gimic_test(open-shell/density-file)
# the atom line of MOL in the layouts of the interface scripts; see test/mol-atom-line/test
add_test(
  NAME
    mol-atom-line
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/mol-atom-line/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/mol-atom-line
           --case=${PROJECT_SOURCE_DIR}/test/benzene
  )
gimic_test(benzene/edens)
# calc=edens: the electron count on a numgrid grid, open shells, the binary
# .vti and .vtu files; see test/edens/test
add_test(
  NAME edens
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/edens/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/edens
  )
# Essential.velocity=on: Larmor rotation in an atom, the files of benzene;
# see test/velocity/test
add_test(
  NAME velocity
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/velocity/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/velocity
  )
gimic_test(benzene/density-decomposition)
gimic_test(benzene/scan-rotation)
gimic_test(h2o/density-decomposition-g)
gimic_test(h2o/density-decomposition-h)

# calc=divj against itself and against calc=cdens; see test/divj-consistency/test
add_test(
  NAME
    divj-consistency
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/divj-consistency/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/divj-consistency
           --case=${PROJECT_SOURCE_DIR}/test/benzene
  )
# binary .vti files against the ascii ones, through vti2csv; see test/vti-binary/test
add_test(
  NAME
    vti-binary
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/vti-binary/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/vti-binary
           --case=${PROJECT_SOURCE_DIR}/test/benzene
  )
# tropicity: the GPU code path against the CPU code; see
# test/tropicity-offload/test
add_test(
  NAME
    tropicity-offload
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/tropicity-offload/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/tropicity-offload
           --case=${PROJECT_SOURCE_DIR}/test/benzene/tropicity-capture
  )
# the Properties keywords and the binary .vtu files; see test/properties/test
add_test(
  NAME
    properties
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/properties/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/properties
           --case=${PROJECT_SOURCE_DIR}/test/c4h4/read-grid
  )
# rotational g tensor and spin-rotation tensors against Dalton and PySCF
add_test(
  NAME
    rotational
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/rotational/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/rotational
  )
# current induced by a nuclear magnetic moment: shielding by reciprocity
# and the orbital part of the spin-spin couplings against PySCF
add_test(
  NAME
    nuclear-moment
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nuclear-moment/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/nuclear-moment
  )
# four-component current density (xdens4c, experimental): against the
# four-component trace at points and the analytic DHF shieldings of PySCF
add_test(
  NAME
    four-component
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/four-component/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/four-component
           --verbose
  )
# four-component spin-spin couplings (nucleus with xdens4c, format version
# 4, experimental): the current of a nuclear moment against the
# four-component trace at points and the couplings of pyscf.prop.ssc.dhf
add_test(
  NAME
    four-component-nucleus
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/four-component-nucleus/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/four-component-nucleus
           --verbose
  )
# four-component current density of open shells (xdens4c, format version
# 3, experimental): orbital and Curie parts against the four-component
# trace at points and the analytic shieldings of PySCF
add_test(
  NAME
    four-component-open
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/four-component-open/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/four-component-open
           --verbose
  )
# two-component current density of open shells (xdens2c, format version
# 2, experimental): orbital and Curie parts against the current of the
# spinors at points
add_test(
  NAME
    two-component-open
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/two-component-open/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/two-component-open
           --verbose
  )

# two-component current density (xdens2c, experimental): against the
# current of the spinors at points, the curl of a Gaussian and XDENS
add_test(
  NAME
    two-component
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/two-component/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/two-component
           --verbose
  )
# current density in a finite magnetic field (xdensff, experimental):
# against the current of the orbitals at points and against linear response
add_test(
  NAME
    finite-field
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/finite-field/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/finite-field
           --verbose
  )
# the same from Turbomole's spinors (turbo2xdensff.py): against pyscf.london
# for the same spinors; skipped without numpy
add_test(
  NAME
    turbomole-finite-field
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/turbomole-finite-field/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/turbomole-finite-field
           --verbose
  )
set_tests_properties(turbomole-finite-field PROPERTIES SKIP_RETURN_CODE 77)
# properties of a finite-field current (xdensff with prop=on, gimic-prepare
# --mode shielding with XDENS_FF): the field at the nuclei and the magnetic
# moment against linear response and analytic expectation values; skipped
# without numgrid
add_test(
  NAME
    finite-field-properties
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/finite-field-properties/test
           --binary-dir=${PROJECT_BINARY_DIR}/bin
           --work-dir=${PROJECT_BINARY_DIR}/test/finite-field-properties
           --verbose
  )
set_tests_properties(finite-field-properties PROPERTIES SKIP_RETURN_CODE 77)
# tools/nics2vti.py: the induced magnetic field from mpshift NICS points
add_test(
  NAME
    nics2vti
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/nics2vti/test
           --source-dir=${PROJECT_SOURCE_DIR}
           --work-dir=${PROJECT_BINARY_DIR}/test/nics2vti
  )
# tools/pyscf2gimic/pyscf2nics.py: NICS points from PySCF against those of
# mpshift (skipped without PySCF and pyscf-properties)
add_test(
  NAME
    pyscf2nics
  COMMAND
    ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/pyscf2nics/test
           --source-dir=${PROJECT_SOURCE_DIR}
           --work-dir=${PROJECT_BINARY_DIR}/test/pyscf2nics
  )
set_tests_properties(pyscf2nics PROPERTIES SKIP_RETURN_CODE 77)
# a serial build would pass these trivially
if(ENABLE_OPENMP)
  gimic_thread_test(cdens-closed-shell benzene/3d 1,4,16)
  gimic_thread_test(cdens-open-shell open-shell/3d 1,4)
  gimic_thread_test(integration-closed-shell benzene/integration-gauss 1,4,16)
  gimic_thread_test(integration-open-shell open-shell/integration 1,4,16)
  gimic_thread_test(tropicity-cdens benzene/tropicity-cdens 1,4)
  gimic_thread_test(tropicity-capture benzene/tropicity-capture 1,4)
  gimic_thread_test(tropicity-integration benzene/tropicity-integration 1,4)
  gimic_thread_test(profile benzene/profile 1,4)
  gimic_thread_test(divj-closed-shell benzene/divj 1,4,16)
  gimic_thread_test(edens-closed-shell benzene/edens 1,4,16)
endif()

# tr(D S) must be a whole number: a MOL file with the contractions in the
# wrong order stops the run; see test/electron-count/test
add_test(
  NAME electron-count
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/electron-count/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/electron-count
  )

# Advanced.testing: the testing-only switches stop unless named, see
# test/testing-keyword/test
add_test(
  NAME testing-keyword
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/testing-keyword/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/testing-keyword
  )

# XDENS: all layouts of the file give the same numbers, see
# test/read-density/test
add_test(
  NAME read-density
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/read-density/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/read-density
  )

# calc=integral: the sign with a reference centre does not depend on the
# field or on the way the plane is given, see test/reference-centre/test
add_test(
  NAME reference-centre
  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/test/reference-centre/test
          --binary-dir=${PROJECT_BINARY_DIR}/bin
          --work-dir=${PROJECT_BINARY_DIR}/test/reference-centre
  )
