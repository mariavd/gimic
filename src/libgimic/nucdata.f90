!
! Nuclear data for the rotational g tensor and the spin-rotation tensors:
! the mass of the most abundant isotope of each element (u) and the mass
! number and nuclear g factor of its usual NMR isotope (1H, 13C, 14N, 17O,
! 19F, ...; g = 0 where there is none). H to Rn.
!
! The numbers are those of PySCF (pyscf.data.elements.COMMON_ISOTOPE_MASSES
! and pyscf.data.nucprop.ISOTOPE_GYRO, the latter from the EasySpin isotope
! table), so that results can be compared digit by digit.
!
module nucdata_module
    use kinds_module
    implicit none

    integer, parameter :: NUCDATA_MAX = 86

    ! proton mass and atomic mass unit in electron masses, the fine
    ! structure constant, hartree in kHz (CODATA 2018)
    real(DP), parameter :: PROTON_MASS_AU = 1836.15267343d0
    real(DP), parameter :: AMU_AU = 1822.888486209d0
    real(DP), parameter :: ALPHA_FS = 7.2973525693d-3
    real(DP), parameter :: HARTREE_KHZ = 6.579683920502d12

    character(2), dimension(NUCDATA_MAX), parameter :: nuc_symbol = (/ &
        'H ', 'He', 'Li', 'Be', 'B ', 'C ', &
        'N ', 'O ', 'F ', 'Ne', 'Na', 'Mg', &
        'Al', 'Si', 'P ', 'S ', 'Cl', 'Ar', &
        'K ', 'Ca', 'Sc', 'Ti', 'V ', 'Cr', &
        'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', &
        'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', &
        'Rb', 'Sr', 'Y ', 'Zr', 'Nb', 'Mo', &
        'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', &
        'In', 'Sn', 'Sb', 'Te', 'I ', 'Xe', &
        'Cs', 'Ba', 'La', 'Ce', 'Pr', 'Nd', &
        'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', &
        'Ho', 'Er', 'Tm', 'Yb', 'Lu', 'Hf', &
        'Ta', 'W ', 'Re', 'Os', 'Ir', 'Pt', &
        'Au', 'Hg', 'Tl', 'Pb', 'Bi', 'Po', &
        'At', 'Rn' /)

    real(DP), dimension(NUCDATA_MAX), parameter :: nuc_mass = (/ &
        1.007825d0, 4.002603d0, 7.016004d0, 9.012182d0, 11.009305d0, 12.000000d0, &
        14.003074d0, 15.994915d0, 18.998403d0, 19.992440d0, 22.989770d0, 23.985042d0, &
        26.981538d0, 27.976927d0, 30.973762d0, 31.972071d0, 34.968853d0, 39.962383d0, &
        38.963707d0, 39.962591d0, 44.955910d0, 47.947947d0, 50.943964d0, 51.940512d0, &
        54.938050d0, 55.934942d0, 58.933200d0, 57.935348d0, 62.929601d0, 63.929147d0, &
        68.925581d0, 73.921178d0, 74.921596d0, 79.916522d0, 78.918338d0, 83.911507d0, &
        84.911789d0, 87.905614d0, 88.905848d0, 89.904704d0, 92.906378d0, 97.905408d0, &
        98.907216d0, 101.904350d0, 102.905504d0, 105.903483d0, 106.905093d0, 113.903358d0, &
        114.903878d0, 119.902197d0, 120.903818d0, 129.906223d0, 126.904468d0, 131.904154d0, &
        132.905447d0, 137.905241d0, 138.906348d0, 139.905435d0, 140.907648d0, 141.907719d0, &
        144.912744d0, 151.919729d0, 152.921227d0, 157.924101d0, 158.925343d0, 163.929171d0, &
        164.930319d0, 165.930290d0, 168.934211d0, 173.938858d0, 174.940768d0, 179.946549d0, &
        180.947996d0, 183.950933d0, 186.955751d0, 191.961479d0, 192.962924d0, 194.964774d0, &
        196.966552d0, 201.970626d0, 204.974412d0, 207.976636d0, 208.980383d0, 208.982416d0, &
        209.987131d0, 222.017570d0 /)

    integer, dimension(NUCDATA_MAX), parameter :: nuc_nmr_isotope = (/ &
        1, 3, 7, 9, 11, 13, &
        14, 17, 19, 21, 23, 25, &
        27, 29, 31, 33, 35, 40, &
        39, 43, 45, 47, 51, 53, &
        55, 57, 59, 61, 63, 67, &
        69, 73, 75, 77, 79, 83, &
        85, 87, 89, 91, 93, 95, &
        99, 101, 103, 105, 107, 111, &
        115, 119, 121, 125, 127, 129, &
        133, 137, 139, 140, 141, 143, &
        147, 147, 153, 157, 159, 161, &
        165, 167, 169, 171, 175, 177, &
        181, 183, 187, 187, 193, 195, &
        197, 199, 205, 207, 209, 209, &
        210, 209 /)

    real(DP), dimension(NUCDATA_MAX), parameter :: nuc_g = (/ &
        5.58569468d0, -4.25499544d0, 2.17095100d0, -0.78495000d0, 1.79243260d0, 1.40482360d0, &
        0.40376100d0, -0.75751600d0, 5.25773600d0, -0.44119800d0, 1.47834800d0, -0.34218000d0, &
        1.45660280d0, -1.11058000d0, 2.26320000d0, 0.42921400d0, 0.54791620d0, 0.00000000d0, &
        0.26098000d0, -0.37637000d0, 1.35899000d0, -0.31539000d0, 1.47106000d0, -0.31636000d0, &
        1.38130000d0, 0.18090000d0, 1.32200000d0, -0.50001000d0, 1.48240000d0, 0.35019200d0, &
        1.34439000d0, -0.19543730d0, 0.95965000d0, 1.07008000d0, 1.40426700d0, -0.21570400d0, &
        0.54119200d0, -0.24284000d0, -0.27483080d0, -0.52144800d0, 1.37120000d0, -0.36570000d0, &
        1.26320000d0, -0.28800000d0, -0.17680000d0, -0.25700000d0, -0.22714000d0, -1.18977000d0, &
        1.23130000d0, -2.09456000d0, 1.34540000d0, -1.77701020d0, 1.12531000d0, -1.55595000d0, &
        0.73772140d0, 0.62491000d0, 0.79515600d0, 0.00000000d0, 1.71020000d0, -0.30430000d0, &
        0.73700000d0, -0.23200000d0, 0.61340000d0, -0.22650000d0, 1.34300000d0, -0.19200000d0, &
        1.66800000d0, -0.16110000d0, -0.46200000d0, 0.98734000d0, 0.63780000d0, 0.22670000d0, &
        0.67729000d0, 0.23556950d0, 1.28790000d0, 0.12930380d0, 0.10910000d0, 1.21900000d0, &
        0.09716400d0, 1.01177100d0, 3.27642920d0, 1.18512000d0, 0.91340000d0, 1.50000000d0, &
        0.00000000d0, 0.00000000d0 /)

contains
    ! atomic number of an element symbol in any case (0: not known)
    function element_number(symbol) result(z)
        character(*), intent(in) :: symbol
        integer :: z

        character(2) :: s, t
        integer :: i, c

        s = adjustl(symbol)
        do i=1, 2
            c = iachar(s(i:i))
            if (i == 1 .and. c >= iachar('a') .and. c <= iachar('z')) then
                s(i:i) = achar(c - 32)
            else if (i == 2 .and. c >= iachar('A') .and. c <= iachar('Z')) then
                s(i:i) = achar(c + 32)
            end if
        end do
        do z=1, NUCDATA_MAX
            t = nuc_symbol(z)
            if (s == t) return
        end do
        z = 0
    end function
end module

! vim:et:sw=4:ts=4
