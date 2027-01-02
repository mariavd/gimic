
if (NOT DEFINED CFOUR_ROOT)
    if (EXISTS $ENV{CFOUR_ROOT})
        set(CFOUR_ROOT $ENV{CFOUR_ROOT})
    else()
        set(CFOUR_ROOT /usr/local/cfour)
    endif()
endif()

configure_file(MOL2mol.sh.in MOL2mol.sh)
configure_file(qgimic.sh.in qgimic.sh)
configure_file(grd2node.sh.in grd2node.sh)
configure_file(quesys.sh.in quesys.sh) 

configure_file(jfilter.py.in jfilter.py) 
configure_file(turbo2gimic.py.in turbo2gimic.py)
configure_file(sortorbitals.py.in sortorbitals.py)
configure_file(unstructured_grid_gen.py.in unstructured_grid_gen.py)
configure_file(gimic-prepare.py.in gimic-prepare @ONLY)
configure_file(vti2csv.py.in vti2csv)

install(PROGRAMS 
    ${CMAKE_CURRENT_BINARY_DIR}/MOL2mol.sh
    ${CMAKE_CURRENT_BINARY_DIR}/qgimic.sh
    ${CMAKE_CURRENT_BINARY_DIR}/grd2node.sh
    ${CMAKE_CURRENT_BINARY_DIR}/quesys.sh
    ${CMAKE_CURRENT_BINARY_DIR}/turbo2gimic.py
    ${CMAKE_CURRENT_SOURCE_DIR}/turbo2xdensff.py
    ${CMAKE_CURRENT_SOURCE_DIR}/stagnation-edges.py
    ${CMAKE_CURRENT_SOURCE_DIR}/streamfunction-plot.py
    ${CMAKE_CURRENT_SOURCE_DIR}/finite-field-table.py
    ${CMAKE_CURRENT_SOURCE_DIR}/nics2vti.py
    ${CMAKE_CURRENT_BINARY_DIR}/sortorbitals.py
    ${CMAKE_CURRENT_BINARY_DIR}/unstructured_grid_gen.py
    ${CMAKE_CURRENT_BINARY_DIR}/gimic-prepare
    ${CMAKE_CURRENT_BINARY_DIR}/vti2csv
    ${CMAKE_CURRENT_SOURCE_DIR}/pyscf2gimic/pyscf2gimic.py
    ${CMAKE_CURRENT_SOURCE_DIR}/pyscf2gimic/pyscf2nics.py
    ${CMAKE_CURRENT_SOURCE_DIR}/pyscf2gimic/xdens4c.py
    ${CMAKE_CURRENT_SOURCE_DIR}/pyscf2gimic/xdens4c_open.py
    ${CMAKE_CURRENT_SOURCE_DIR}/pyscf2gimic/xdens2c.py
    ${CMAKE_CURRENT_SOURCE_DIR}/pyscf2gimic/xdens2c_open.py
    ${CMAKE_CURRENT_SOURCE_DIR}/pyscf2gimic/xdensff.py
    ${CMAKE_CURRENT_SOURCE_DIR}/g092gimic/Gaussian2gimic.py
    DESTINATION bin
    )

# imported by Gaussian2gimic.py, which looks for it in its own directory
install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/g092gimic/BasisSet.py
    DESTINATION bin
    )

# the SLURM header gimic-prepare uses for --slurm (copy to ~/.gimic/jobscript-header and edit)
install(FILES ${PROJECT_SOURCE_DIR}/jobscripts/src/jobscript-header
    DESTINATION share/gimic
    )

install(DIRECTORY QCTools 
#   DESTINATION ${PYTHON_SITE_INSTALL_DIR}
    DESTINATION bin 
    FILES_MATCHING PATTERN *.py
    )
