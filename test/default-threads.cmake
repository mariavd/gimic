# Read by ctest before it runs the tests. Without OMP_NUM_THREADS, OpenMP
# starts one thread per core, on a large shared node far more than the small
# test cases can use: the threads then mostly wait for each other. A value
# set by the user, or by the CI, is kept.
if("$ENV{OMP_NUM_THREADS}" STREQUAL "")
  cmake_host_system_information(RESULT _cores QUERY NUMBER_OF_LOGICAL_CORES)
  if(_cores GREATER 4)
    set(_cores 4)
  endif()
  set(ENV{OMP_NUM_THREADS} ${_cores})
endif()
