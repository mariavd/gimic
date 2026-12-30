!
!  Tunable parameters
!
module settings_module
    use kinds_module
    implicit none

    integer(I4) :: debug_level=0

    type settings_t
        character(256) :: title
        character(128) :: debug_file
        logical :: dryrun
        logical :: show_axis
        character(16) :: calc
        character(128) :: basis
        character(128) :: xdens
        character(128) :: mofile
        ! current induced by the magnetic moment of this nucleus instead of
        ! by a uniform field (0: uniform field); densities from xdens_nuc
        integer(I4) :: nucleus=0
        character(128) :: xdens_nuc
        ! spin densities induced by the nuclear moments (Fermi-contact part
        ! of the spin-spin coupling); used when the file exists
        character(128) :: xdens_nuc_spin='XDENS_NUC_SPIN'
        real(DP), dimension(3) :: nucleus_pos=0.d0
        ! experimental: four-component first-order densities (XDENS4C, see
        ! doc/four-component-density-format.md) instead of xdens
        character(128) :: xdens4c=''
        ! open-shell XDENS4C files (format version 3): total, orbital or
        ! curie; the Curie part is for Properties.temperature
        character(16) :: xdens4c_part='total'
        logical :: four_c=.false.
        ! experimental: two-component densities (XDENS_2C, see
        ! doc/two-component-density-format.md) instead of xdens; the current
        ! computed from them is the 'total', the 'orbital' or the 'spin' one
        character(128) :: xdens2c=''
        character(16) :: xdens2c_current='total'
        ! open-shell XDENS_2C files (format version 2): total, orbital or
        ! curie, as xdens4c_part
        character(16) :: xdens2c_part='total'
        logical :: two_c=.false.
        ! experimental: the density of a calculation in a finite magnetic
        ! field (XDENS_FF, see doc/finite-field-density-format.md) instead
        ! of xdens. ff_field is the field of the file in atomic units, set
        ! when the file has been read (ff_field_known)
        character(128) :: xdensff=''
        character(16) :: xdensff_current='total'
        logical :: finite_field=.false.
        logical :: ff_field_known=.false.
        real(DP), dimension(3) :: ff_field=0.d0
        ! common gauge origin (xdens2c, xdensff without London orbitals)
        real(DP), dimension(3) :: gauge_origin=0.d0
        character(128) :: density
        real(DP), dimension(3) :: magnet
        ! the magnet keyword is in the input (a tiny vector is not "absent")
        logical :: magnet_given=.false.
        character(2) :: magnet_axis
        logical :: is_uhf=.false.
        logical :: use_spherical=.false.
        logical :: use_giao=.true.
        logical :: use_diamag=.true.
        logical :: use_paramag=.true.
        logical :: acid=.false.
        ! the other two parts of the current density tensor, see
        ! tensor_parts_plots: the isotropically averaged Lorentz force
        ! density (antisymmetric part) and a third of the trace
        logical :: lorentz=.false.
        logical :: trace=.false.
        logical :: jmod=.false.
        logical :: prop=.false.
        ! anapole magnetizability with prop=on, see anapole_property
        logical :: anapole=.false.
        logical :: anapole_origin_set=.false.
        real(DP), dimension(3) :: anapole_origin=0.d0
        ! streamline tracing for the tropicity, see tropicity_module
        logical :: tropicity=.false.
        real(DP) :: trop_step=0.5d0      ! largest step along the streamline (bohr)
        real(DP) :: trop_accuracy=1.d-5  ! error allowed in one step (bohr)
        real(DP) :: trop_tol=0.1d0       ! closure tolerance (bohr)
        real(DP) :: trop_length=100.d0   ! maximum path length (bohr)
        ! grid points within this distance of a streamline, in units of the
        ! grid spacing, take its label (0: follow every grid point)
        real(DP) :: trop_capture=0.5d0
        real(DP) :: screen_thrs
        logical :: use_screening
        integer(I4), dimension(2) :: morange
        integer(I4) :: lip_order
        real(DP) :: divj_step=1.d-3
        ! with calc=divj: also curl J and the Q criterion, see divj_class
        logical :: vorticity=.false.
        ! electron velocity J/rho with calc=cdens, see velocity_class
        logical :: velocity=.false.
        real(DP) :: velocity_cutoff=1.d-4  ! density below which v is zero
        ! stop if tr(D S) is not a whole number (Advanced.check_electrons)
        logical :: check_electrons=.true.
        ! run with a density for a common gauge origin
        ! (Advanced.allow_common_origin)
        logical :: allow_common_origin=.false.
        ! .vti files as text instead of binary (Advanced.vti_format=ascii)
        logical :: vti_ascii=.false.
        ! .vtu files as text instead of binary (Advanced.vtu_format=ascii)
        logical :: vtu_ascii=.false.
        ! with prop=on: what is computed (Properties section)
        logical :: shielding=.true.
        logical :: magnetizability=.true.
        ! nuclei whose shieldings are computed; not allocated = all
        integer(I4), allocatable :: nuclei(:)
        ! rotational g tensor and spin-rotation tensors with prop=on, see
        ! rotational_property
        logical :: rotational_g=.false.
        ! hyperfine couplings and the spin part of the shielding (open
        ! shells), see hyperfine_property; the temperature in K
        logical :: hyperfine=.false.
        real(DP) :: temperature=298.15d0
        ! EPR g tensor from the spin current (open shells), see
        ! gtensor_property: effective charges of the one-electron spin-orbit
        ! operator, or one charge per atom (0 for the default)
        logical :: gtensor=.false.
        logical :: so_effective_charges=.true.
        real(DP), allocatable :: so_charges(:)
        logical :: spin_rotation=.false.
        ! Properties.rotational_density=electronic: write xi - xi_dia and
        ! sigma - sigma_dia densities instead of those of g and M
        logical :: rotational_density_electronic=.false.
        ! per atom, 0 = the default: isotope mass (u) and nuclear g factor
        real(DP), allocatable :: isotope_masses(:)
        real(DP), allocatable :: nuclear_g(:)
    end type

    type(settings_t), save :: settings
end module

! vim:et:sw=4:ts=4
