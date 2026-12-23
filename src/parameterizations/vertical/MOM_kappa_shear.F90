! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Shear-dependent mixing following Jackson et al. 2008.
module MOM_kappa_shear

use MOM_cpu_clock,         only : cpu_clock_id, cpu_clock_begin, cpu_clock_end
use MOM_cpu_clock,         only : CLOCK_MODULE_DRIVER, CLOCK_MODULE, CLOCK_ROUTINE
use MOM_diag_mediator,     only : post_data, register_diag_field, safe_alloc_ptr
use MOM_diag_mediator,     only : diag_ctrl, time_type
use MOM_debugging,         only : hchksum, Bchksum
use MOM_error_handler,     only : MOM_error, is_root_pe, FATAL, WARNING, NOTE
use MOM_file_parser,       only : get_param, log_version, param_file_type
use MOM_grid,              only : ocean_grid_type
use MOM_interface_heights, only : thickness_to_dz
use MOM_unit_scaling,      only : unit_scale_type
use MOM_variables,         only : thermo_var_ptrs
use MOM_verticalGrid,      only : verticalGrid_type
use MOM_EOS,               only : calculate_density_derivs
use MOM_EOS,               only : calculate_density, calculate_specific_vol_derivs

implicit none ; private

#include <MOM_memory.h>
#include "do_concurrent_compat.h"

public Calculate_kappa_shear, Calc_kappa_shear_vertex, kappa_shear_init
public kappa_shear_is_used, kappa_shear_at_vertex

! A note on unit descriptions in comments: MOM6 uses units that can be rescaled for dimensional
! consistency testing. These are noted in comments with units like Z, H, L, and T, along with
! their mks counterparts with notation like "a velocity [Z T-1 ~> m s-1]".  If the units
! vary with the Boussinesq approximation, the Boussinesq variant is given first.

!> This control structure holds the parameters that regulate shear mixing
type, public :: Kappa_shear_CS ; private
  real    :: RiNo_crit       !< The critical shear Richardson number for
                             !! shear-entrainment [nondim]. The theoretical value is 0.25.
                             !! The values found by Jackson et al. are 0.25-0.35.
  real    :: Shearmix_rate   !< A nondimensional rate scale for shear-driven
                             !! entrainment [nondim].  The value given by Jackson et al.
                             !! is 0.085-0.089.
  real    :: FRi_curvature   !<   A constant giving the curvature of the function
                             !! of the Richardson number that relates shear to
                             !! sources in the kappa equation [nondim].
                             !! The values found by Jackson et al. are -0.97 - -0.89.
  real    :: C_N             !<   The coefficient for the decay of TKE due to
                             !! stratification (i.e. proportional to N*tke) [nondim].
                             !! The values found by Jackson et al. are 0.24-0.28.
  real    :: C_S             !<   The coefficient for the decay of TKE due to
                             !! shear (i.e. proportional to |S|*tke) [nondim].
                             !! The values found by Jackson et al. are 0.14-0.12.
  real    :: lambda          !<   The coefficient for the buoyancy length scale
                             !! in the kappa equation [nondim].
                             !! The values found by Jackson et al. are 0.82-0.81.
  real    :: lambda2_N_S     !<   The square of the ratio of the coefficients of
                             !! the buoyancy and shear scales in the diffusivity
                             !! equation, 0 to eliminate the shear scale [nondim].
  real    :: lz_rescale      !<   A coefficient to rescale the distance to the nearest
                             !! solid boundary. This adjustment is to account for
                             !! regions where 3 dimensional turbulence prevents the
                             !! growth of shear instabilities [nondim].
  real    :: TKE_bg          !<   The background level of TKE [Z2 T-2 ~> m2 s-2].
  real    :: kappa_0         !<   The background diapycnal diffusivity [H Z T-1 ~> m2 s-1 or Pa s]
  real    :: kappa_seed      !<   A moderately large seed value of diapycnal diffusivity that
                             !! is used as a starting turbulent diffusivity in the iterations
                             !! to finding an energetically constrained solution for the
                             !! shear-driven diffusivity [H Z T-1 ~> m2 s-1 or Pa s]
  real    :: kappa_trunc     !< Diffusivities smaller than this are rounded to 0 [H Z T-1 ~> m2 s-1 or Pa s]
  real    :: kappa_tol_err   !<   The fractional error in kappa that is tolerated [nondim].
  real    :: Prandtl_turb    !< Prandtl number used to convert Kd_shear into viscosity [nondim].
  integer :: nkml            !<   The number of layers in the mixed layer, as
                             !! treated in this routine.  If the pieces of the
                             !! mixed layer are not to be treated collectively,
                             !! nkml is set to 1.
  integer :: max_RiNo_it     !< The maximum number of iterations that may be used
                             !! to estimate the instantaneous shear-driven mixing.
  integer :: max_KS_it       !< The maximum number of iterations that may be used
                             !! to estimate the time-averaged diffusivity.
  logical :: dKdQ_iteration_bug !< If true. use an older, dimensionally inconsistent estimate of
                             !! the derivative of diffusivity with energy in the Newton's method
                             !! iteration.  The bug causes under-corrections when dz > 1m.
  logical :: KS_at_vertex    !< If true, do the calculations of the shear-driven mixing
                             !! at the cell vertices (i.e., the vorticity points).
  logical :: eliminate_massless !< If true, massless layers are merged with neighboring
                             !! massive layers in this calculation.
                             !  I can think of no good reason why this should be false. - RWH
  real    :: vel_underflow   !< Velocity components smaller than vel_underflow
                             !! are set to 0 [L T-1 ~> m s-1].
  real    :: kappa_src_max_chg !< The maximum permitted increase in the kappa source within an
                             !! iteration relative to the local source [nondim].  This must be
                             !! greater than 1.  The lower limit for the permitted fractional
                             !! decrease is (1 - 0.5/kappa_src_max_chg).  These limits could
                             !! perhaps be made dynamic with an improved iterative solver.
  real    :: VS_GeoMean_Kdmin !< A minimum diffusivity for computing the horizontal averages
                             !! when using the geometric mean with VERTEX_SHEAR=True.  The model
                             !! is sensitive to this value, which is a drawback of using the
                             !! geometric average as currently implemented.
  logical :: psurf_bug       !< If true, do a simple average of the cell surface pressures to get a
                             !! surface pressure at the corner if VERTEX_SHEAR=True.  Otherwise mask
                             !! out any land points in the average.
  logical :: all_layer_TKE_bug !< If true, report back the latest estimate of TKE instead of the
                             !! time average TKE when there is mass in all layers.  Otherwise always
                             !! report the time-averaged TKE, as is currently done when there
                             !! are some massless layers.
  logical :: VS_viscosity_bug !< If true, use a bug in the calculation of the viscosity that sets
                             !! it to zero for all vertices that are on a coastline.
  logical :: vertex_shear_OBC_bug !< If false, use extra masking when interpolating thicknesses to velocity
                             !! points for setting up the shear velocities at vertices to avoid using
                             !! external thicknesses at open boundaries.  When OBCs are not in use,
                             !! this parameter does not change answers, but true is more efficient.
  logical :: VS_GeometricMean !< If true use geometric averaging for Kd from vertices to tracer points
  logical :: VS_ThicknessMean !< If true use thickness weighting when averaging Kd from vertices to
                             !! tracer points
  logical :: restrictive_tolerance_check !< If false, uses the less restrictive tolerance check to
                             !! determine if a timestep is acceptable for the KS_it outer iteration
                             !! loop, as the code was originally written.  True uses the more
                             !! restrictive check.
!  logical :: layer_stagger = .false. ! If true, do the calculations centered at
                             !  layers, rather than the interfaces.
  integer :: niblock         !< The i block size used in the kappa shear calculations [nondim].
  integer :: njblock         !< The j block size used in the kappa shear calculations [nondim].
  logical :: debug = .false. !< If true, write verbose debugging messages.
  type(diag_ctrl), pointer :: diag => NULL() !< A structure that is used to
                             !! regulate the timing of diagnostic output.
  !>@{ Diagnostic IDs
  integer :: id_Kd_shear = -1, id_TKE = -1, id_Kd_vertex = -1, &
             id_S2_init = -1, id_N2_init = -1, id_S2_mean = -1, id_N2_mean = -1
  !>@}
end type Kappa_shear_CS

! integer :: id_clock_project, id_clock_KQ, id_clock_avg, id_clock_setup

contains

!> Subroutine for calculating shear-driven diffusivity and TKE in tracer columns
subroutine Calculate_kappa_shear(u_in, v_in, h, tv, p_surf, kappa_io, tke_io, &
                                 kv_io, dt, G, GV, US, CS)
  type(ocean_grid_type),   intent(in)    :: G      !< The ocean's grid structure.
  type(verticalGrid_type), intent(in)    :: GV     !< The ocean's vertical grid structure.
  type(unit_scale_type),   intent(in)    :: US     !< A dimensional unit scaling type
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),   &
                           intent(in)    :: u_in   !< Initial zonal velocity [L T-1 ~> m s-1].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),   &
                           intent(in)    :: v_in   !< Initial meridional velocity [L T-1 ~> m s-1].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),   &
                           intent(in)    :: h      !< Layer thicknesses [H ~> m or kg m-2].
  type(thermo_var_ptrs),   intent(in)    :: tv     !< A structure containing pointers to any
                                                   !! available thermodynamic fields. Absent fields
                                                   !! have NULL ptrs.
  real, dimension(:,:),    pointer       :: p_surf !< The pressure at the ocean surface [R L2 T-2 ~> Pa] (or NULL).
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)+1), &
                           intent(inout) :: kappa_io !< The diapycnal diffusivity at each interface
                                                   !! [H Z T-1 ~> m2 s-1 or kg m-1 s-1].  Initially this
                                                   !! is the value from the previous timestep, which may
                                                   !! accelerate the iteration toward convergence.
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)+1), &
                           intent(out) :: tke_io   !< The turbulent kinetic energy per unit mass at
                                                   !! each interface (not layer!) [Z2 T-2 ~> m2 s-2].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)+1), &
                           intent(inout) :: kv_io  !< The vertical viscosity at each interface
                                                   !! (not layer!) [H Z T-1 ~> m2 s-1 or Pa s]. This discards any
                                                   !! previous value (i.e. it is intent out) and
                                                   !! simply sets Kv = Prandtl * Kd_shear
  real,                    intent(in)    :: dt     !< Time increment [T ~> s].
  type(Kappa_shear_CS),    pointer       :: CS     !< The control structure returned by a previous
                                                   !! call to kappa_shear_init.

  ! Local variables
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)+1) :: &
    diag_N2_init, & ! Diagnostic of N2 as provided to this routine [T-2 ~> s-2]
    diag_S2_init, & ! Diagnostic of S2 as provided to this routine [T-2 ~> s-2]
    diag_N2_mean, & ! Diagnostic of N2 averaged over the timestep applied [T-2 ~> s-2]
    diag_S2_mean    ! Diagnostic of S2 averaged over the timestep applied [T-2 ~> s-2]

  real, dimension(merge(G%iec-G%isc+1, CS%niblock, CS%niblock==0), &
                  merge(G%jec-G%jsc+1, CS%njblock, CS%njblock==0), SZK_(GV)+1) :: &
    kappa, &        ! The shear-driven diapycnal diffusivity at an interface [H Z T-1 ~> m2 s-1 or Pa s]
    tke, &          ! The Turbulent Kinetic Energy per unit mass at an interface [Z2 T-2 ~> m2 s-2].
    kappa_avg, &    ! The time-weighted average of kappa [H Z T-1 ~> m2 s-1 or Pa s]
    tke_avg, &      ! The time-weighted average of TKE [Z2 T-2 ~> m2 s-2]
    N2_init, &      ! N2 as provided to this routine on the vertically reduced grid,
                    ! valid only for K=1:nzc+1 [T-2 ~> s-2].
    S2_init, &      ! S2 as provided to this routine on the vertically reduced grid,
                    ! valid only for K=1:nzc+1 [T-2 ~> s-2].
    N2_mean, &      ! The time-weighted average of N2 on the vertically reduced grid,
                    ! valid only for K=1:nzc+1 [T-2 ~> s-2].
    S2_mean, &      ! The time-weighted average of S2 on the vertically reduced grid,
                    ! valid only for K=1:nzc+1 [T-2 ~> s-2].
    kf, &           ! The fractional weight of interface kc+1 for
                    ! interpolating back to the original index space [nondim].
    u, &            ! The zonal velocity after a timestep of mixing [L T-1 ~> m s-1].
    v, &            ! The meridional velocity after a timestep of mixing [L T-1 ~> m s-1].
    T, &            ! The potential temperature after a timestep of mixing [C ~> degC].
    Sal, &          ! The salinity after a timestep of mixing [S ~> ppt].
    Pressure, &     ! The pressure after a timestep of mixing [R L2 T-2 ~> Pa].
    I_dz_int, &     ! The inverse of the distance between velocity & density points
                    ! above and below an interface [Z-1 ~> m-1].  This is used to
                    ! calculate N2, shear and fluxes
    T_int, &        ! The temperature interpolated to an interface [C ~> degC].
    Sal_int, &      ! The salinity interpolated to an interface [S ~> ppt].
    dbuoy_dT, &     ! The partial derivative of buoyancy with changes in temperature [Z T-2 C-1 ~> m s-2 degC-1]
    dbuoy_dS, &     ! The partial derivative of buoyancy with changes in salinity [Z T-2 S-1 ~> m s-2 ppt-1]
    dSpV_dT, &      ! The partial derivative of specific volume with changes in temperature [R-1 C-1 ~> m3 kg-1 degC-1]
    dSpV_dS, &      ! The partial derivative of specific volume with changes in salinity [R-1 S-1 ~> m3 kg-1 ppt-1]
    rho_int, &      ! The in situ density interpolated to an interface [R ~> kg m-3]
    kappa_full, &   ! kappa mapped back to the original interfaces [H Z T-1 ~> m2 s-1 or Pa s]
    tke_full        ! tke mapped back to the original interfaces [Z2 T-2 ~> m2 s-2].

  integer, dimension(merge(G%iec-G%isc+1, CS%niblock, CS%niblock==0), &
                     merge(G%jec-G%jsc+1, CS%njblock, CS%njblock==0), SZK_(GV)+1) :: &
    kc              ! The index map between the original
                    ! interfaces and the interfaces with massless layers
                    ! merged into nearby massive layers.
  integer, dimension(merge(G%iec-G%isc+1, CS%niblock, CS%niblock==0), &
                     merge(G%jec-G%jsc+1, CS%njblock, CS%njblock==0)) :: &
    nzc_2d             ! The number of interfaces in the column after massless layers
                    ! have been merged into nearby massive layers.

  real, dimension(merge(G%iec-G%isc+1, CS%niblock, CS%niblock==0), &
                  merge(G%jec-G%jsc+1, CS%njblock, CS%njblock==0), SZK_(GV)+1) :: &
    c1          ! c1 is used in the tridiagonal (and similar) solvers [nondim].
  real, dimension(merge(G%iec-G%isc+1, CS%niblock, CS%niblock==0), &
                  merge(G%jec-G%jsc+1, CS%njblock, CS%njblock==0), SZK_(GV)) :: &
    dz_3d, &    ! Vertical distance between interface heights [Z ~> m], block-local.
    Idz, &      ! The inverse of the thickness of the merged layers [H-1 ~> m2 kg-1].
    h_lay, &    ! The layer thickness [H ~> m or kg m-2]
    dz_lay, &   ! The geometric layer thickness in height units [Z ~> m]
    u0xdz, &    ! The initial zonal velocity times dz [H L T-1 ~> m2 s-1 or kg m-1 s-1]
    v0xdz, &    ! The initial meridional velocity times dz [H L T-1 ~> m2 s-1 or kg m-1 s-1]
    T0xdz, &    ! The initial temperature times thickness [C H ~> degC m or degC kg m-2] or if
                ! temperature is not a state variable, the density times thickness [R H ~> kg m-2 or kg2 m-5]
    S0xdz       ! The initial salinity times dz [S H ~> ppt m or ppt kg m-2].

  real, dimension(merge(G%iec-G%isc+1, CS%niblock, CS%niblock==0), &
                  merge(G%jec-G%jsc+1, CS%njblock, CS%njblock==0)) :: &
    f2_2d       ! The squared Coriolis parameter of each column [T-2 ~> s-2].
  logical, dimension(merge(G%iec-G%isc+1, CS%niblock, CS%niblock==0), &
                     merge(G%jec-G%jsc+1, CS%njblock, CS%njblock==0)) :: &
    do_col      ! True for the ocean columns
  real :: surface_pres  ! The top surface pressure [R L2 T-2 ~> Pa].
  real :: b1            ! The inverse of the pivot in the tridiagonal equations [H-1 ~> m-1 or m2 kg-1].
  real :: d1            ! 1 - c1 in the tridiagonal equations [nondim]
  real :: bd1           ! A term in the denominator of b1 [H ~> m or kg m-2].
  real :: a_a, a_b      ! Tridiagonal coupling coefficients [H ~> m or kg m-2].
  real :: c1_kp1        ! Cached upper-diagonal factor in tridiagonal solve [nondim].
  real :: u_n, v_n      ! Cached velocity values in tridiagonal back-substitution [L T-1 ~> m s-1].
  real :: T_n, S_n      ! Cached temperature [C] and salinity [S] in back-substitution.
  real :: dz_in_lay     !   The running sum of the thickness in a layer [H ~> m or kg m-2]
  real :: k0dt          ! The background diffusivity times the timestep [H Z ~> m2 or kg m-1]
  real :: gR0           ! A conversion factor from H to pressure, Rho_0 times g in Boussinesq
                        ! mode, or just g when non-Boussinesq [R L2 T-2 H-1 ~> kg m-2 s-2 or m s-2].
  real :: g_R0          ! g_R0 is a rescaled version of g/Rho [Z R-1 T-2 ~> m4 kg-1 s-2].
  real :: dz_massless   ! A layer thickness that is considered massless [H ~> m or kg m-2]
  logical :: use_temperature  !  If true, temperature and salinity have been
                        ! allocated and are being used as state variables.
  integer, dimension(3,2) :: EOSdom    !< 1-based EOS domain density deriv calculations
  integer :: is, ie, js, je, i, j, k, nz, nzc
  integer :: nii, njj   ! The block sizes actually used, with 0 resolved to the full domain.
  integer :: isb, ieb   ! I-block bounds of the current block.
  integer :: jsb, jeb   ! J-block bounds of the current block.
  integer :: iie, jje   ! Valid block-local end bounds for blocked loops.
  integer :: ii, jj     ! Block-local 1-based i and j indices.
  integer :: nzc_max    ! Maximum value of nzc across domain

  is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec ; nz = GV%ke

  nii = merge(ie-is+1, CS%niblock, CS%niblock==0)
  njj = merge(je-js+1, CS%njblock, CS%njblock==0)

  use_temperature = associated(tv%T)

  k0dt = dt*CS%kappa_0
  gR0 = GV%H_to_RZ * GV%g_Earth
  g_R0 = GV%g_Earth_Z_T2 / GV%Rho0
  dz_massless = 0.1*sqrt((US%Z_to_m*GV%m_to_H)*k0dt)
  nzc_max = 0

  if ((CS%id_N2_init>0) .or. CS%debug) diag_N2_init(:,:,:) = 0.0
  if ((CS%id_S2_init>0) .or. CS%debug) diag_S2_init(:,:,:) = 0.0
  if (CS%id_N2_mean>0) diag_N2_mean(:,:,:) = 0.0
  if (CS%id_S2_mean>0) diag_S2_mean(:,:,:) = 0.0

  !---------------------------------------
  ! Work on each column.
  !---------------------------------------

  ! Diagnostics to allocated to avoid large transfers to and from the device.
  !$omp target enter data map(alloc: diag_N2_init, diag_S2_init, diag_N2_mean, diag_S2_mean)

  !$omp target enter data map(alloc: h_lay, dz_lay, u0xdz, v0xdz, T0xdz, S0xdz, kf, kc, kappa, Idz, &
  !$omp &                            tke, kappa_avg, tke_avg, N2_init, S2_init, N2_mean, S2_mean, &
  !$omp &                            dbuoy_dT, dbuoy_dS, dSpV_dT, dSpV_dS, rho_int, T_int, Sal_int, &
  !$omp &                            pressure, I_dz_int, u, v, T, Sal, nzc_2d, c1, &
  !$omp &                            kappa_full, tke_full, dz_3d, f2_2d, do_col )

  do jsb=js,je,njj ; do isb=is,ie,nii
    ieb = min(isb + nii - 1, ie)
    jeb = min(jsb + njj - 1, je)
    iie = ieb - isb + 1 ; jje = jeb - jsb + 1

    ! Convert layer thicknesses into geometric thickness in height units.
    call thickness_to_dz(h, tv, dz_3d, G, GV, US, niB=nii, njB=njj, do_offload=.true., &
                         i_lo=isb, i_hi=ieb, j_lo=jsb, j_hi=jeb)

    ! Zero out arrays passed to density derivative calculation to prevent uninitialized values
    ! from entering call. Keeping this out of the per-column k-loop so it vectorizes on the CPU
    do concurrent( k=1:nz+1, jj=1:jje, ii=1:iie )
      T_int(ii,jj,k) = 0.0 ; Sal_int(ii,jj,k) = 0.0 ; pressure(ii,jj,k) = 0.0
      kappa(ii,jj,K) = CS%kappa_seed
    enddo

    nzc_max = 0

    do concurrent (jj=1:jje, ii=1:iie) &
                 DO_LOCALITY(local(nzc, surface_pres, dz_in_lay, b1, d1, bd1, a_a, a_b, c1_kp1)) &
                 DO_LOCALITY(local(u_n, v_n, T_n, S_n, i, j, k)) &
                 DO_LOCALITY(reduce(max: nzc_max))
      i = isb + ii - 1 ; j = jsb + jj - 1
      do_col(ii,jj) = (G%mask2dT(i,j) > 0.0)
      f2_2d(ii,jj) = 0.25 * ((G%Coriolis2Bu(I,J) + G%Coriolis2Bu(I-1,J-1)) + &
                             (G%Coriolis2Bu(I,J-1) + G%Coriolis2Bu(I-1,J)))
      if (do_col(ii,jj)) then

      ! Store a transposed version of the initial arrays.
      ! Any elimination of massless layers would occur here.
      if (CS%eliminate_massless) then
        nzc = 1
        ! This section just finds massive layers and sets the values of
        ! various variables in those layers.
        do k=1,nz
          ! Zero out the thicknesses of all layers, even if they are unused.
          h_lay(ii,jj,k) = 0.0 ; dz_lay(ii,jj,k) = 0.0 ; u0xdz(ii,jj,k) = 0.0 ; v0xdz(ii,jj,k) = 0.0
          T0xdz(ii,jj,k) = 0.0 ; S0xdz(ii,jj,k) = 0.0

          ! Add a new layer if this one has mass.
          ! if ((h_lay(nzc) > 0.0) .and. (h_1d(k) > dz_massless)) nzc = nzc+1
          if ((k>CS%nkml) .and. (h_lay(ii,jj,nzc) > 0.0) .and. (h(i,j,k) > dz_massless)) then
            nzc = nzc+1
          endif

          kc(ii,jj,k) = nzc
          h_lay(ii,jj,nzc) = h_lay(ii,jj,nzc) + h(i,j,k)
          dz_lay(ii,jj,nzc) = dz_lay(ii,jj,nzc) + dz_3d(ii,jj,k)
          u0xdz(ii,jj,nzc) = u0xdz(ii,jj,nzc) + u_in(i,j,k)*h(i,j,k)
          v0xdz(ii,jj,nzc) = v0xdz(ii,jj,nzc) + v_in(i,j,k)*h(i,j,k)
          if (use_temperature) then
            T0xdz(ii,jj,nzc) = T0xdz(ii,jj,nzc) + tv%T(i,j,k)*h(i,j,k)
            S0xdz(ii,jj,nzc) = S0xdz(ii,jj,nzc) + tv%S(i,j,k)*h(i,j,k)
          else
            T0xdz(ii,jj,nzc) = T0xdz(ii,jj,nzc) + GV%Rlay(k)*h(i,j,k)
            S0xdz(ii,jj,nzc) = S0xdz(ii,jj,nzc) + GV%Rlay(k)*h(i,j,k)
          endif
        enddo
        kc(ii,jj,nz+1) = nzc+1

        ! Set up Idz as the inverse of layer thicknesses.
        do k=1,nzc ; Idz(ii,jj,k) = 1.0 / h_lay(ii,jj,k) ; enddo

        !   Now determine kf, the fractional weight of interface kc when
        ! interpolating between interfaces kc and kc+1.
        kf(ii,jj,1) = 0.0 ; dz_in_lay = h(i,j,1)
        do k=2,nz
          if (kc(ii,jj,k) > kc(ii,jj,k-1)) then
            kf(ii,jj,k) = 0.0
            dz_in_lay = h(i,j,k)
          else
            kf(ii,jj,k) = dz_in_lay*Idz(ii,jj,kc(ii,jj,k))
            dz_in_lay = dz_in_lay + h(i,j,k)
          endif
        enddo
        kf(ii,jj,nz+1) = 0.0
      else
        do k=1,nz
          h_lay(ii,jj,k) = h(i,j,k)
          dz_lay(ii,jj,k) = dz_3d(ii,jj,k)
          u0xdz(ii,jj,k) = u_in(i,j,k)*h_lay(ii,jj,k) ; v0xdz(ii,jj,k) = v_in(i,j,k)*h_lay(ii,jj,k)
        enddo
        if (use_temperature) then
          do k=1,nz
            T0xdz(ii,jj,k) = tv%T(i,j,k)*h_lay(ii,jj,k) ; S0xdz(ii,jj,k) = tv%S(i,j,k)*h_lay(ii,jj,k)
          enddo
        else
          do k=1,nz
            T0xdz(ii,jj,k) = GV%Rlay(k)*h_lay(ii,jj,k) ; S0xdz(ii,jj,k) = GV%Rlay(k)*h_lay(ii,jj,k)
          enddo
        endif
        nzc = nz
        do k=1,nzc+1 ; kc(ii,jj,k) = k ; kf(ii,jj,k) = 0.0 ; enddo
      endif

      ! Get inverse of layer thicknesses for applying background diffisivity
      !   Set up I_dz_int as the inverse of the distance between
      ! adjacent layer centers.
      I_dz_int(ii,jj,1) = 2.0 / dz_lay(ii,jj,1)
      do K=2,nzc
        I_dz_int(ii,jj,K) = 2.0 / (dz_lay(ii,jj,K-1) + dz_lay(ii,jj,K))
      enddo
      I_dz_int(ii,jj,nzc+1) = 2.0 / dz_lay(ii,jj,nzc)

      ! Get velocities, thickness, and thermodynamic tracers after background diffusion step
      ! Determine the velocities and thicknesses after eliminating massless
      ! layers and applying a time-step of background diffusion.
      if (nzc > 1) then
        a_b = k0dt*I_dz_int(ii,jj,2)
        b1 = 1.0 / (h_lay(ii,jj,1) + a_b)
        u_n = b1 * u0xdz(ii,jj,1) ; v_n = b1 * v0xdz(ii,jj,1)
        T_n = b1 * T0xdz(ii,jj,1) ; S_n = b1 * S0xdz(ii,jj,1)
        u(ii,jj,1) = u_n ; v(ii,jj,1) = v_n ; T(ii,jj,1) = T_n ; Sal(ii,jj,1) = S_n
        c1(ii,jj,2) = a_b * b1 ; d1 = h_lay(ii,jj,1) * b1 ! = 1 - c1
        do k=2,nzc-1
          a_a = a_b
          bd1 = h_lay(ii,jj,k) + d1*a_a
          a_b = k0dt*I_dz_int(ii,jj,k+1)
          b1 = 1.0 / (bd1 + a_b)
          u_n = b1 * (u0xdz(ii,jj,k) + a_a*u_n) ; u(ii,jj,k) = u_n
          v_n = b1 * (v0xdz(ii,jj,k) + a_a*v_n) ; v(ii,jj,k) = v_n
          T_n = b1 * (T0xdz(ii,jj,k) + a_a*T_n) ; T(ii,jj,k) = T_n
          S_n = b1 * (S0xdz(ii,jj,k) + a_a*S_n) ; Sal(ii,jj,k) = S_n
          c1(ii,jj,k+1) = a_b * b1 ; d1 = bd1 * b1 ! d1 = 1 - c1
        enddo
        ! rho or T and S have insulating boundary conditions, u & v use no-slip
        ! bottom boundary conditions (if kappa0 > 0).
        ! For no-slip bottom boundary conditions
        a_a = a_b
        b1 = 1.0 / ((h_lay(ii,jj,nzc) + d1*a_a) + k0dt*I_dz_int(ii,jj,nzc+1))
        u_n = b1 * (u0xdz(ii,jj,nzc) + a_a*u_n) ; u(ii,jj,nzc) = u_n
        v_n = b1 * (v0xdz(ii,jj,nzc) + a_a*v_n) ; v(ii,jj,nzc) = v_n
        ! For insulating boundary conditions
        b1 = 1.0 / (h_lay(ii,jj,nzc) + d1*a_a)
        T_n = b1 * (T0xdz(ii,jj,nzc) + a_a*T_n) ; T(ii,jj,nzc) = T_n
        S_n = b1 * (S0xdz(ii,jj,nzc) + a_a*S_n) ; Sal(ii,jj,nzc) = S_n
        do k=nzc-1,1,-1
          c1_kp1 = c1(ii,jj,k+1)
          u_n = u(ii,jj,k) + c1_kp1*u_n ; u(ii,jj,k) = u_n
          v_n = v(ii,jj,k) + c1_kp1*v_n ; v(ii,jj,k) = v_n
          T_n = T(ii,jj,k) + c1_kp1*T_n ; T(ii,jj,k) = T_n
          S_n = Sal(ii,jj,k) + c1_kp1*S_n ; Sal(ii,jj,k) = S_n
        enddo
      else
        ! This is correct, but probably unnecessary.
        b1 = 1.0 / (h_lay(ii,jj,1) + k0dt*I_dz_int(ii,jj,2))
        u(ii,jj,1) = b1 * u0xdz(ii,jj,1) ; v(ii,jj,1) = b1 * v0xdz(ii,jj,1)
        b1 = 1.0 / h_lay(ii,jj,1)
        T(ii,jj,1) = b1 * T0xdz(ii,jj,1) ; Sal(ii,jj,1) = b1 * S0xdz(ii,jj,1)
      endif

      ! Get T,S and pressure at interfaces for calculating dbuoy_dT and dbuoy_dS
      surface_pres = 0.0 ; if (associated(p_surf)) surface_pres = p_surf(i,j)
      if (use_temperature) then
        pressure(ii,jj,1) = surface_pres
        do k=2,nzc
          pressure(ii,jj,k) = pressure(ii,jj,k-1) + gR0*h_lay(ii,jj,k-1)
          T_int(ii,jj,k) = 0.5*(T(ii,jj,k-1) + T(ii,jj,k))
          Sal_int(ii,jj,k) = 0.5*(Sal(ii,jj,k-1) + Sal(ii,jj,k))
        enddo
      endif

      ! Save the number of collapsed layers for each column
      nzc_2d(ii,jj) = nzc
      nzc_max = max( nzc_max, nzc)
      else
        nzc_2d(ii,jj) = 0
      endif

    enddo ! end of the loop over the ocean columns


    ! Get dbouy_Dt and dbouy_DS
    ! Calculate thermodynamic coefficients and an initial estimate of N2.
    if (nzc_max > 0) then
      if (use_temperature) then
        if (GV%Boussinesq .or. GV%semi_Boussinesq) then
          EOSdom(1,1) = 1 ; EOSdom(1,2) = iie
          EOSdom(2,1) = 1 ; EOSdom(2,2) = jje
          EOSdom(3,1) = 2 ; EOSdom(3,2) = nzc_max
          call calculate_density_derivs(T_int, Sal_int, pressure, dbuoy_dT, dbuoy_dS, &
                                        tv%eqn_of_state, EOSdom, scale=-g_R0 )
        else
          ! These should perhaps be combined into a single call to calculate the thermal expansion
          ! and haline contraction coefficients?
          !$omp target update from(T_int, Sal_int, pressure, nzc_2d)
          do jj=1,jje ; do ii=1,iie
            if (G%mask2dT(isb+ii-1, jsb+jj-1) > 0.0) then
              nzc = nzc_2d(ii,jj)
              call calculate_specific_vol_derivs(T_int(ii,jj,:), Sal_int(ii,jj,:), pressure(ii,jj,:), &
                                            dSpV_dT(ii,jj,:), dSpV_dS(ii,jj,:), tv%eqn_of_state, (/2,nzc/) )
              call calculate_density(T_int(ii,jj,:), Sal_int(ii,jj,:), pressure(ii,jj,:), &
                                     rho_int(ii,jj,:), tv%eqn_of_state, (/2,nzc/) )
              do K=2,nzc
                dbuoy_dT(ii,jj,K) = GV%g_Earth_Z_T2 * (rho_int(ii,jj,K) * dSpV_dT(ii,jj,K))
                dbuoy_dS(ii,jj,K) = GV%g_Earth_Z_T2 * (rho_int(ii,jj,K) * dSpV_dS(ii,jj,K))
              enddo
            endif
          enddo ; enddo
          !$omp target update to(dbuoy_dT, dbuoy_dS)
        endif
      elseif (GV%Boussinesq .or. GV%semi_Boussinesq) then
        !$omp target update from(nzc_2d)
        do jj=1,jje ; do ii=1,iie
          if (G%mask2dT(isb+ii-1, jsb+jj-1) > 0.0) then
            nzc = nzc_2d(ii,jj)
            do K=1,nzc+1 ; dbuoy_dT(ii,jj,K) = -g_R0 ; dbuoy_dS(ii,jj,K) = 0.0 ; enddo
          endif
        enddo ; enddo
        !$omp target update to(dbuoy_dT, dbuoy_dS)
      else
        !$omp target update from(nzc_2d)
        do jj=1,jje ; do ii=1,iie
          if (G%mask2dT(isb+ii-1, jsb+jj-1) > 0.0) then
            nzc = nzc_2d(ii,jj)
            do K=1,nzc+1 ; dbuoy_dS(ii,jj,K) = 0.0 ; enddo
            dbuoy_dT(ii,jj,1) = -GV%g_Earth_Z_T2 / GV%Rlay(1)
            do K=2,nzc
              dbuoy_dT(ii,jj,K) = -GV%g_Earth_Z_T2 / (0.5*(GV%Rlay(K-1) + GV%Rlay(K)))
            enddo
            dbuoy_dT(ii,jj,nzc+1) = -GV%g_Earth_Z_T2 / GV%Rlay(nzc)
          endif
        enddo ; enddo
        !$omp target update to(dbuoy_dT, dbuoy_dS)
      endif
    endif

    call kappa_shear_block(kappa, tke, dt, nzc_2d, f2_2d, do_col, dbuoy_dT, dbuoy_dS, h_lay, dz_lay, &
                           I_dz_int, kappa_avg, u, v, T, Sal, tke_avg, N2_init, S2_init, N2_mean, S2_mean, &
                           CS, GV, US, nii, njj, iie, jje, nzc_max)

    do concurrent( jj=1:jje, ii=1:iie ) DO_LOCALITY(local( k, i, j ))
      i = isb + ii - 1 ; j = jsb + jj - 1
      if (do_col(ii,jj)) then

      ! call cpu_clock_begin(id_clock_setup)
      ! Extrapolate from the vertically reduced grid back to the original layers.
      if (nz == nzc_2d(ii,jj)) then
        do K=1,nz+1
          kappa_full(ii,jj,K) = kappa_avg(ii,jj,K)
          if (CS%all_layer_TKE_bug) then
            tke_full(ii,jj,K) = tke(ii,jj,K)
          else
            tke_full(ii,jj,K) = tke_avg(ii,jj,K)
          endif
        enddo
        if (CS%id_N2_mean>0) then ; do K=1,nz+1
          diag_N2_mean(i,j,K) = N2_mean(ii,jj,K)
        enddo ; endif
        if (CS%id_S2_mean>0) then ; do K=1,nz+1
          diag_S2_mean(i,j,K) = S2_mean(ii,jj,K)
        enddo ; endif
        if ((CS%id_N2_init>0) .or. CS%debug) then ; do K=1,nz+1
          diag_N2_init(i,j,K) = N2_init(ii,jj,K)
        enddo ; endif
        if ((CS%id_S2_init>0) .or. CS%debug) then ; do K=1,nz+1
          diag_S2_init(i,j,K) = S2_init(ii,jj,K)
        enddo ; endif
      else
        do K=1,nz+1
          if (kf(ii,jj,K) == 0.0) then
            kappa_full(ii,jj,K) = kappa_avg(ii,jj,kc(ii,jj,K))
            tke_full(ii,jj,K) = tke_avg(ii,jj,kc(ii,jj,K))
          else
            kappa_full(ii,jj,K) = (1.0-kf(ii,jj,K)) * kappa_avg(ii,jj,kc(ii,jj,K)) + kf(ii,jj,K) &
                                  * kappa_avg(ii,jj,kc(ii,jj,K)+1)
            tke_full(ii,jj,K) = (1.0-kf(ii,jj,K)) * tke_avg(ii,jj,kc(ii,jj,K)) + kf(ii,jj,K) &
                                * tke_avg(ii,jj,kc(ii,jj,K)+1)
          endif
        enddo
        if ((CS%id_N2_mean>0) .or. (CS%id_S2_mean>0) .or. &
            (CS%id_N2_init>0) .or. (CS%id_S2_init>0) .or. CS%debug) then
          do K=1,nz+1
            if (kf(ii,jj,K) == 0.0) then
              if (CS%id_N2_mean>0) diag_N2_mean(i,j,K) = N2_mean(ii,jj,kc(ii,jj,K))
              if (CS%id_S2_mean>0) diag_S2_mean(i,j,K) = S2_mean(ii,jj,kc(ii,jj,K))
              if ((CS%id_N2_init>0) .or. CS%debug) diag_N2_init(i,j,K) = N2_init(ii,jj,kc(ii,jj,K))
              if ((CS%id_S2_init>0) .or. CS%debug) diag_S2_init(i,j,K) = S2_init(ii,jj,kc(ii,jj,K))
            else
              if (CS%id_N2_mean>0) &
                diag_N2_mean(i,j,K) = (1.0-kf(ii,jj,K)) * N2_mean(ii,jj,kc(ii,jj,K)) + kf(ii,jj,K) &
                                      * N2_mean(ii,jj,kc(ii,jj,K)+1)
              if (CS%id_S2_mean>0) &
                diag_S2_mean(i,j,K) = (1.0-kf(ii,jj,K)) * S2_mean(ii,jj,kc(ii,jj,K)) + kf(ii,jj,K) &
                                      * S2_mean(ii,jj,kc(ii,jj,K)+1)
              if ((CS%id_N2_init>0) .or. CS%debug) &
                diag_N2_init(i,j,K) = (1.0-kf(ii,jj,K)) * N2_init(ii,jj,kc(ii,jj,K)) + kf(ii,jj,K) &
                                      * N2_init(ii,jj,kc(ii,jj,K)+1)
              if ((CS%id_S2_init>0) .or. CS%debug) &
                diag_S2_init(i,j,K) = (1.0-kf(ii,jj,K)) * S2_init(ii,jj,kc(ii,jj,K)) + kf(ii,jj,K) &
                                      * S2_init(ii,jj,kc(ii,jj,K)+1)
            endif
          enddo
        endif
      endif ! end of if (nz == nzc)

      ! call cpu_clock_end(id_clock_setup)
    else  ! Land points, still inside the i,j-loop.
      do K=1,nz+1
        kappa_full(ii,jj,K) = 0.0 ; tke_full(ii,jj,K) = 0.0
      enddo
      if (CS%id_N2_mean>0) then ; do K=1,nz+1
        diag_N2_mean(i,j,K) = 0.0
      enddo ; endif
      if (CS%id_S2_mean>0) then ; do K=1,nz+1
        diag_S2_mean(i,j,K) = 0.0
      enddo ; endif
      if ((CS%id_N2_init>0) .or. CS%debug) then ; do K=1,nz+1
        diag_N2_init(i,j,K) = 0.0
      enddo ; endif
      if ((CS%id_S2_init>0) .or. CS%debug) then ; do K=1,nz+1
        diag_S2_init(i,j,K) = 0.0
      enddo ; endif
    endif ; enddo ! end of j-loop, ! end of i-loop, !end of if (G%mask2dT(i,j) > 0.0)

    ! Write the results to full domain output arrays outside of ji loop to vectorize on CPU
    ! This mirrors what Calc_kappa_shear_vertex already does with kappa_full and tke_full.
    do concurrent( K=1:nz+1, jj=1:jje, ii=1:iie ) DO_LOCALITY(local(i, j))
      i = isb + ii - 1 ; j = jsb + jj - 1
      kappa_io(i,j,K) = kappa_full(ii,jj,K)
      tke_io(i,j,K) = tke_full(ii,jj,K)
      kv_io(i,j,K) = kappa_full(ii,jj,K) * CS%Prandtl_turb
    enddo

  enddo ; enddo ! end of the i- and j-block loops

  if (CS%debug) then
    !$omp target update from( diag_N2_init, diag_S2_init, kappa_io, tke_io )
    call hchksum(diag_N2_init, "kappa_shear N2_init", G%HI, unscale=US%s_to_T**2)
    call hchksum(diag_S2_init, "kappa_shear S2_init", G%HI, unscale=US%s_to_T**2)
    call hchksum(kappa_io, "kappa", G%HI, unscale=GV%HZ_T_to_m2_s)
    call hchksum(tke_io, "tke", G%HI, unscale=US%Z_to_m**2*US%s_to_T**2)
  endif

  if (CS%id_Kd_shear > 0) then
    !$omp target update from(kappa_io)
    call post_data(CS%id_Kd_shear, kappa_io, CS%diag)
  endif
  if (CS%id_TKE > 0) then
    !$omp target update from(tke_io)
    call post_data(CS%id_TKE, tke_io, CS%diag)
  endif
  if (CS%id_N2_init > 0) then
    !$omp target update from(diag_N2_init)
    call post_data(CS%id_N2_init, diag_N2_init, CS%diag)
  endif
  if (CS%id_S2_init > 0) then
    !$omp target update from(diag_S2_init)
    call post_data(CS%id_S2_init, diag_S2_init, CS%diag)
  endif
  if (CS%id_N2_mean > 0) then
    !$omp target update from(diag_N2_mean)
    call post_data(CS%id_N2_mean, diag_N2_mean, CS%diag)
  endif
  if (CS%id_S2_mean > 0) then
    !$omp target update from(diag_S2_mean)
    call post_data(CS%id_S2_mean, diag_S2_mean, CS%diag)
  endif

  !$omp target exit data map(delete: h_lay, dz_3d, dz_lay, u0xdz, v0xdz, T0xdz, S0xdz, kf, kc, kappa, Idz, &
  !$omp &                            tke, kappa_avg, tke_avg, N2_init, S2_init, N2_mean, S2_mean, &
  !$omp &                            diag_N2_init, diag_S2_init, diag_N2_mean, diag_S2_mean, &
  !$omp &                            dbuoy_dT, dbuoy_dS, dSpV_dT, dSpV_dS, rho_int, T_int, Sal_int, &
  !$omp &                            pressure, I_dz_int, u, v, T, Sal, c1, nzc_2d, &
  !$omp &                            kappa_full, tke_full, f2_2d, do_col )

end subroutine Calculate_kappa_shear


!> Subroutine for calculating shear-driven diffusivity and TKE in corner columns
subroutine Calc_kappa_shear_vertex(u_in, v_in, h, T_in, S_in, tv, p_surf, kappa_io, tke_io, &
                                   kv_io, dt, G, GV, US, CS)
  type(ocean_grid_type),   intent(in)    :: G      !< The ocean's grid structure.
  type(verticalGrid_type), intent(in)    :: GV     !< The ocean's vertical grid structure.
  type(unit_scale_type),    intent(in)   :: US     !< A dimensional unit scaling type
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)),   &
                           intent(in)    :: u_in   !< Initial zonal velocity [L T-1 ~> m s-1].
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)),   &
                           intent(in)    :: v_in   !< Initial meridional velocity [L T-1 ~> m s-1].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),   &
                           intent(in)    :: h      !< Layer thicknesses [H ~> m or kg m-2].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),   &
                           intent(in)    :: T_in   !< Layer potential temperatures [C ~> degC]
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),   &
                           intent(in)    :: S_in   !< Layer salinities [S ~> ppt]
  type(thermo_var_ptrs),   intent(in)    :: tv     !< A structure containing pointers to any
                                                   !! available thermodynamic fields. Absent fields
                                                   !! have NULL ptrs.
  real, dimension(:,:),    pointer       :: p_surf !< The pressure at the ocean surface [R L2 T-2 ~> Pa]
                                                   !! (or NULL).
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)+1), &
                           intent(out)   :: kappa_io !< The diapycnal diffusivity at each interface
                                                   !! (not layer!) [H Z T-1 ~> m2 s-1 or kg m-1 s-1].
  real, dimension(SZIB_(G),SZJB_(G),SZK_(GV)+1), &
                           intent(out)   :: tke_io !< The turbulent kinetic energy per unit mass at
                                                   !! each interface (not layer!) [Z2 T-2 ~> m2 s-2].
  real, dimension(SZIB_(G),SZJB_(G),SZK_(GV)+1), &
                           intent(inout) :: kv_io  !< The vertical viscosity at each interface
                                                   !! [H Z T-1 ~> m2 s-1 or Pa s].
                                                   !! The previous value is used to initialize kappa
                                                   !! in the vertex columns as Kappa = Kv/Prandtl
                                                   !! to accelerate the iteration toward convergence.
  real,                    intent(in)    :: dt     !< Time increment [T ~> s].
  type(Kappa_shear_CS),    pointer       :: CS     !< The control structure returned by a previous
                                                   !! call to kappa_shear_init.

  ! Local variables
  real, dimension(SZIB_(G),SZJB_(G),SZK_(GV)+1) :: &
    diag_N2_init, & ! Diagnostic of N2 as provided to this routine [T-2 ~> s-2]
    diag_S2_init, & ! Diagnostic of S2 as provided to this routine [T-2 ~> s-2]
    diag_N2_mean, & ! Diagnostic of N2 averaged over the timestep applied [T-2 ~> s-2]
    diag_S2_mean, & ! Diagnostic of S2 averaged over the timestep applied [T-2 ~> s-2]
    kappa_vertex    ! Diffusivity at interfaces and vertices [H Z T-1 ~> m2 s-1 or Pa s]

  real, dimension(G%iecB-(G%isc-1)+2, G%jecB-(G%jsc-1)+2, SZK_(GV)) :: &
    dz_3d, &        ! Vertical distance between interface heights [Z ~> m], over the whole domain, with
                    ! one more column and row than the vertices to support the corner reads.
    h_at_u, &       ! A mask-weighted thickness interpolated to u-points [H ~> m or kg m-2]
    h_at_v          ! A mask-weighted thickness interpolated to v-points [H ~> m or kg m-2]
  real, dimension(G%iecB-(G%isc-1)+1, G%jecB-(G%jsc-1)+1, SZK_(GV)) :: &
    h_vrt, &        ! h interpolated to vertices [H ~> m or kg m-2].
    dz_vrt, &       ! Vertical distance between interface heights [Z ~> m].
    u_vrt, v_vrt, & ! u_in and v_in interpolated to vertices [L T-1 ~> m s-1].
    T_vrt, S_vrt, rho_vrt ! T [C ~> degC], S [S ~> ppt], and rho [R ~> kg m-3] at vertices.
  real, dimension(merge(G%iecB-(G%isc-1)+1, CS%niblock, CS%niblock==0), &
                  merge(G%jecB-(G%jsc-1)+1, CS%njblock, CS%njblock==0), SZK_(GV)) :: &
    Idz, &      ! The inverse of the thickness of the merged layers [H-1 ~> m2 kg-1].
    h_lay, &    ! The layer thickness [H ~> m or kg m-2]
    dz_lay, &   ! The geometric layer thickness in height units [Z ~> m]
    u0xdz, &    ! The initial zonal velocity times dz [L H T-1 ~> m2 s-1 or kg m-1 s-1].
    v0xdz, &    ! The initial meridional velocity times dz [H L T-1 ~> m2 s-1 or kg m-1 s-1]
    T0xdz, &    ! The initial temperature times dz [C H ~> degC m or degC kg m-2]
    S0xdz       ! The initial salinity times dz [S H ~> ppt m or ppt kg m-2]
  real, dimension(merge(G%iecB-(G%isc-1)+1, CS%niblock, CS%niblock==0), &
                  merge(G%jecB-(G%jsc-1)+1, CS%njblock, CS%njblock==0), SZK_(GV)+1) :: &
    kappa, &    ! The shear-driven diapycnal diffusivity at an interface [H Z T-1 ~> m2 s-1 or Pa s]
    tke, &      ! The Turbulent Kinetic Energy per unit mass at an interface [Z2 T-2 ~> m2 s-2].
    kappa_avg, & ! The time-weighted average of kappa [H Z T-1 ~> m2 s-1 or Pa s]
    tke_avg, &  ! The time-weighted average of TKE [Z2 T-2 ~> m2 s-2].
    N2_init, &  ! N2 as provided to this routine [T-2 ~> s-2].
    S2_init, &  ! S2 as provided to this routine [T-2 ~> s-2].
    N2_mean, &  ! The time-weighted average of N2 [T-2 ~> s-2].
    S2_mean, &  ! The time-weighted average of S2 [T-2 ~> s-2].
    I_dz_int, & ! The inverse of the distance between velocity & density points
                ! above and below an interface [Z-1 ~> m-1].
    u, v, &     ! The velocities after a timestep of mixing [L T-1 ~> m s-1].
    T, &        ! The potential temperature after a timestep of mixing [C ~> degC].
    Sal, &      ! The salinity after a timestep of mixing [S ~> ppt].
    pressure, & ! The pressure at an interface [R L2 T-2 ~> Pa].
    T_int, &    ! The temperature interpolated to an interface [C ~> degC].
    Sal_int, &  ! The salinity interpolated to an interface [S ~> ppt].
    dbuoy_dT, & ! The partial derivative of buoyancy with changes in temperature [Z T-2 C-1 ~> m s-2 degC-1]
    dbuoy_dS, & ! The partial derivative of buoyancy with changes in salinity [Z T-2 S-1 ~> m s-2 ppt-1]
    dSpV_dT, &  ! The partial derivative of specific volume with changes in temperature [R-1 C-1 ~> m3 kg-1 degC-1]
    dSpV_dS, &  ! The partial derivative of specific volume with changes in salinity [R-1 S-1 ~> m3 kg-1 ppt-1]
    rho_int, &  ! The in situ density interpolated to an interface [R ~> kg m-3]
    kappa_full, & ! kappa mapped back to the original interfaces [H Z T-1 ~> m2 s-1 or Pa s]
    tke_full, & ! tke mapped back to the original interfaces [Z2 T-2 ~> m2 s-2].
    kf          ! The fractional weight of interface kc+1 for
                ! interpolating back to the original index space [nondim].
  real, dimension(merge(G%iecB-(G%isc-1)+1, CS%niblock, CS%niblock==0), &
                  merge(G%jecB-(G%jsc-1)+1, CS%njblock, CS%njblock==0), SZK_(GV)+1) :: &
    c1          ! c1 is used in the tridiagonal (and similar) solvers [nondim].

  real, dimension(merge(G%iecB-(G%isc-1)+1, CS%niblock, CS%niblock==0), &
                  merge(G%jecB-(G%jsc-1)+1, CS%njblock, CS%njblock==0)) :: &
    f2_2d       ! The squared Coriolis parameter of each column [T-2 ~> s-2].
  logical, dimension(merge(G%iecB-(G%isc-1)+1, CS%niblock, CS%niblock==0), &
                     merge(G%jecB-(G%jsc-1)+1, CS%njblock, CS%njblock==0)) :: &
    do_col      ! True for the columns with any open adjacent velocity points
  real :: surface_pres  ! The top surface pressure [R L2 T-2 ~> Pa].

  real :: dz_in_lay     !   The running sum of the thickness in a layer [H ~> m or kg m-2]
  real :: k0dt          ! The background diffusivity times the timestep [H Z ~> m2 or kg m-1]
  real :: dz_massless   ! A layer thickness that is considered massless [H ~> m or kg m-2]
  real :: I_hwt         ! The inverse of the sum of the adjacent masked thickness weights [H-1 ~> m-1 or m2 kg-1]
  real :: I_htot        ! The inverse of the sum of the thicknesses at adjacent vertices [H-1 ~> m-1 or m2 kg-1]
  real :: I_Prandtl     ! The inverse of the turbulent Prandtl number [nondim].
  real :: Prandtl_turb  ! A local copy of the turbulent Prandtl number [nondim].
  real :: b1            ! The inverse of the pivot in the tridiagonal equations [H-1 ~> m-1 or m2 kg-1].
  real :: d1            ! 1 - c1 in the tridiagonal equations [nondim]
  real :: bd1           ! A term in the denominator of b1 [H ~> m or kg m-2].
  real :: a_a, a_b      ! Tridiagonal coupling coefficients [H ~> m or kg m-2].
  real :: c1_kp1        ! Cached upper-diagonal factor in tridiagonal solve [nondim].
  real :: u_n, v_n      ! Cached velocity values in tridiagonal back-substitution [L T-1 ~> m s-1].
  real :: T_n, S_n      ! Cached temperature [C] and salinity [S] in back-substitution.
  real :: gR0           ! A conversion factor from H to pressure, Rho_0 times g in Boussinesq
                        ! mode, or just g when non-Boussinesq [R L2 T-2 H-1 ~> kg m-2 s-2 or m s-2].
  real :: g_R0          ! g_R0 is a rescaled version of g/Rho [Z R-1 T-2 ~> m4 kg-1 s-2].
  logical :: use_temperature  !  If true, temperature and salinity have been
                        ! allocated and are being used as state variables.

  integer, dimension(merge(G%iecB-(G%isc-1)+1, CS%niblock, CS%niblock==0), &
                     merge(G%jecB-(G%jsc-1)+1, CS%njblock, CS%njblock==0), SZK_(GV)+1) :: &
    kc                  ! The index map between the original
                        ! interfaces and the interfaces with massless layers
                        ! merged into nearby massive layers.
  integer, dimension(merge(G%iecB-(G%isc-1)+1, CS%niblock, CS%niblock==0), &
                     merge(G%jecB-(G%jsc-1)+1, CS%njblock, CS%njblock==0)) :: &
    nzc_2d              ! The number of layers in each column after massless layers
                        ! have been merged into nearby massive layers.
  integer, dimension(3,2) :: EOSdom  ! The 1-based domain of indices for the density derivatives
  real :: h_SW, h_SE, h_NW, h_NE ! Thicknesses at adjacent vertices [H ~> m or kg m-2]
  real :: mks_to_HZ_T   ! A factor used to restore dimensional scaling after the geometric mean
                        ! diffusivity is taken using thickness weighted powers [H Z s m-2 T-1 ~> 1]
                        ! or [H Z m s kg-1 T-1 ~> 1]
  real :: H_tiny        ! A sub-roundoff thickness to use in the denominator when calculating
                        ! thickness-weighted averages [H ~> m or kg m-2]
  integer :: IsB, IeB, JsB, JeB, i, j, k, nz, nzc
  integer :: nIV, nJV   ! The numbers of columns and rows of vertices in the whole domain.
  integer :: nIIB, nJJB ! The block sizes in vertices actually used, with 0 resolved to the full domain.
  integer :: IsbB, IebB        ! I-block bounds of the vertices worked on by the current block.
  integer :: JsbB, JebB        ! J-block bounds of the vertices worked on by the current block.
  integer :: iv0, jv0          ! The offsets of the current block in the whole-domain vertex arrays.
  integer :: iv, jv            ! The indices of a vertex in the whole-domain vertex arrays.
  integer :: IIe, JJe          ! Valid block-local end bounds for face-indexed loops.
  integer :: ii, jj            ! Block-local 1-based i and j indices
  integer :: nzc_max           ! Max value of nzc across all columns

  ! Diagnostics that should be deleted?
  isB = G%isc-1 ; ieB = G%iecB ; jsB = G%jsc-1 ; jeB = G%jecB ; nz = GV%ke

  nIV = IeB-IsB+1 ; nJV = JeB-JsB+1
  nIIB = merge(nIV, CS%niblock, CS%niblock==0)
  nJJB = merge(nJV, CS%njblock, CS%njblock==0)

  use_temperature = associated(tv%T)

  k0dt =  dt*CS%kappa_0
  gR0 = GV%H_to_RZ * GV%g_Earth
  g_R0 = GV%g_Earth_Z_T2 / GV%Rho0
  dz_massless = 0.1*sqrt((US%Z_to_m*GV%m_to_H)*k0dt)
  I_Prandtl = 0.0 ; if (CS%Prandtl_turb > 0.0) I_Prandtl = 1.0 / CS%Prandtl_turb
  Prandtl_turb = CS%Prandtl_turb
  H_tiny = 0.5 * GV%H_subroundoff

  !$omp target enter data map(alloc: diag_N2_init, diag_S2_init, diag_N2_mean, diag_S2_mean, &
  !$omp &                            dz_3d, h_at_u, h_at_v, kappa_vertex, h_vrt, dz_vrt, &
  !$omp &                            u_vrt, v_vrt, T_vrt, S_vrt, rho_vrt, kappa_full, tke_full, &
  !$omp &                            Idz, h_lay, dz_lay, u0xdz, v0xdz, T0xdz, S0xdz, &
  !$omp &                            kappa, tke, kappa_avg, tke_avg, N2_init, S2_init, N2_mean, S2_mean, &
  !$omp &                            I_dz_int, u, v, T, Sal, pressure, T_int, Sal_int, dbuoy_dT, dbuoy_dS, &
  !$omp &                            dSpV_dT, dSpV_dS, rho_int, c1, kc, kf, nzc_2d, f2_2d, do_col)

  if ((CS%id_N2_init>0) .or. CS%debug) diag_N2_init(:,:,:) = 0.0
  if ((CS%id_S2_init>0) .or. CS%debug) diag_S2_init(:,:,:) = 0.0
  if (CS%id_N2_mean>0) diag_N2_mean(:,:,:) = 0.0
  if (CS%id_S2_mean>0) diag_S2_mean(:,:,:) = 0.0
  ! Zero kappa_vertex where it is used, which is on the device when it is offloaded, rather than with an array
  ! assignment that only sets the host copy.
  do concurrent (K=1:nz+1, J=G%JsdB:G%JedB, I=G%IsdB:G%IedB)
    kappa_vertex(I,J,K) = 0.0
  enddo

  !   Interpolate the thicknesses, velocities and tracers to the vertices over the whole domain at once, so that
  ! a block of the work below does not recalculate what the neighboring blocks need from the same cells.
  ! Convert layer thicknesses into geometric thickness in height units.
  call thickness_to_dz(h, tv, dz_3d, G, GV, US, niB=nIV+1, njB=nJV+1, do_offload=.true., &
                       i_lo=IsB, i_hi=IeB+1, j_lo=JsB, j_hi=JeB+1)

  if (CS%vertex_shear_OBC_bug) then
    do concurrent( k=1:nz, JJ=1:nJV+1, II=1:nIV ) DO_LOCALITY(local(I, j))
      I = IsB + II - 1 ; j = JsB + JJ - 1
      h_at_u(II,JJ,k) = G%mask2dCu(I,j) * (h(i,j,k) + h(i+1,j,k)) * 0.5
    enddo
    do concurrent( k=1:nz, JJ=1:nJV, II=1:nIV+1 ) DO_LOCALITY(local(i, J))
      i = IsB + II - 1 ; J = JsB + JJ - 1
      h_at_v(II,JJ,k) = G%mask2dCv(i,J) * (h(i,j,k) + h(i,j+1,k)) * 0.5
    enddo
  else
    ! Because G%mask2dCu(I,j) is zero if either G%mask2dT(i,j) or G%mask2dT(i+1,j) except at OBC
    ! faces, the following form give equivalent answers to those above unless OBCs are in use,
    ! although the former is clearly less complicated and costly.
    do concurrent( k=1:nz, JJ=1:nJV+1, II=1:nIV ) DO_LOCALITY(local(I, j))
      I = IsB + II - 1 ; j = JsB + JJ - 1
      h_at_u(II,JJ,k) = G%mask2dCu(I,j) * (G%mask2dT(i,j) * h(i,j,k) + G%mask2dT(i+1,j) * h(i+1,j,k)) / &
                                      (G%mask2dT(i,j) + G%mask2dT(i+1,j) + 1.0e-36)
    enddo
    do concurrent( k=1:nz, JJ=1:nJV, II=1:nIV+1 ) DO_LOCALITY(local(i, J))
      i = IsB + II - 1 ; J = JsB + JJ - 1
      h_at_v(II,JJ,k) = G%mask2dCv(i,J) * (G%mask2dT(i,j) * h(i,j,k) + G%mask2dT(i,j+1) * h(i,j+1,k)) / &
                                      (G%mask2dT(i,j) + G%mask2dT(i,j+1) + 1.0e-36)
    enddo
  endif


  ! Interpolate the various quantities to the corners, using masks.
  do concurrent( k=1:nz, JJ=1:nJV, II=1:nIV ) DO_LOCALITY(local(I_hwt, I, J))
    I = IsB + II - 1 ; J = JsB + JJ - 1
    u_vrt(II,JJ,k) = ( (u_in(I,j,k) * h_at_u(II,JJ,k)) + (u_in(I,j+1,k) * h_at_u(II,JJ+1,k)) ) / &
                ( (h_at_u(II,JJ,k) + h_at_u(II,JJ+1,k)) + H_tiny )
    v_vrt(II,JJ,k) = ( (v_in(i,J,k) * h_at_v(II,JJ,k)) + (v_in(i+1,J,k) * h_at_v(II+1,JJ,k)) ) / &
                ( (h_at_v(II,JJ,k) + h_at_v(II+1,JJ,k)) + H_tiny )
    I_hwt = 1.0 / (((G%mask2dT(i,j) * h(i,j,k) + G%mask2dT(i+1,j+1) * h(i+1,j+1,k)) + &
                    (G%mask2dT(i+1,j) * h(i+1,j,k) + G%mask2dT(i,j+1) * h(i,j+1,k))) + &
                   GV%H_subroundoff)
    if (use_temperature) then
      T_vrt(II,JJ,k) = ( (G%mask2dT(i,j) * (h(i,j,k) * T_in(i,j,k)) + &
                     G%mask2dT(i+1,j+1) * (h(i+1,j+1,k) * T_in(i+1,j+1,k))) + &
                    (G%mask2dT(i+1,j) * (h(i+1,j,k) * T_in(i+1,j,k)) + &
                     G%mask2dT(i,j+1) * (h(i,j+1,k) * T_in(i,j+1,k))) ) * I_hwt
      S_vrt(II,JJ,k) = ( (G%mask2dT(i,j) * (h(i,j,k) * S_in(i,j,k)) + &
                     G%mask2dT(i+1,j+1) * (h(i+1,j+1,k) * S_in(i+1,j+1,k))) + &
                    (G%mask2dT(i+1,j) * (h(i+1,j,k) * S_in(i+1,j,k)) + &
                     G%mask2dT(i,j+1) * (h(i,j+1,k) * S_in(i,j+1,k))) ) * I_hwt
    endif
    h_vrt(II,JJ,k) = ((G%mask2dT(i,j) * h(i,j,k) + G%mask2dT(i+1,j+1) * h(i+1,j+1,k)) + &
                 (G%mask2dT(i+1,j) * h(i+1,j,k) + G%mask2dT(i,j+1) * h(i,j+1,k)) ) / &
                ((G%mask2dT(i,j) + G%mask2dT(i+1,j+1)) + &
                 (G%mask2dT(i+1,j) + G%mask2dT(i,j+1)) + 1.0e-36 )
    dz_vrt(II,JJ,k) = ((G%mask2dT(i,j) * dz_3d(II,JJ,k) + G%mask2dT(i+1,j+1) * dz_3d(II+1,JJ+1,k)) + &
                  (G%mask2dT(i+1,j) * dz_3d(II+1,JJ,k) + G%mask2dT(i,j+1) * dz_3d(II,JJ+1,k)) ) / &
                 ((G%mask2dT(i,j) + G%mask2dT(i+1,j+1)) + &
                  (G%mask2dT(i+1,j) + G%mask2dT(i,j+1)) + 1.0e-36 )
!       h_vrt(II,JJ,k) = 0.25*((h(i,j,k) + h(i+1,j+1,k)) + (h(i+1,j,k) + h(i,j+1,k)))
!       h_vrt(II,JJ,k) = (((h(i,j,k)**2) + (h(i+1,j+1,k)**2)) + &
!                    ((h(i+1,j,k)**2) + (h(i,j+1,k)**2))) * I_hwt
  enddo

  if (.not.use_temperature) then
    do concurrent( k=1:nz, JJ=1:nJV, II=1:nIV )
      rho_vrt(II,JJ,k) = GV%Rlay(k)
    enddo
  endif

  ! The blocks stride by their sizes in vertices.
  do JsbB=JsB,JeB,nJJB ; do IsbB=IsB,IeB,nIIB
    IebB = min(IsbB + nIIB - 1, IeB)
    JebB = min(JsbB + nJJB - 1, JeB)
    IIe = IebB - IsbB + 1 ; JJe = JebB - JsbB + 1
    iv0 = IsbB - IsB ; jv0 = JsbB - JsB

!---------------------------------------
! Work on each column.
!---------------------------------------
    ! Zero out blocked arrays so that the calculate_density_derivs call is defined everywhere it
    ! evaluates, and seed kappa.  Doing this outside of the column loop so that it vectorizes on CPU.
    do concurrent( K=1:nz+1, JJ=1:JJe, II=1:IIe )
      pressure(II,JJ,K) = 0.0 ; T_int(II,JJ,K) = 0.0 ; Sal_int(II,JJ,K) = 0.0
      kappa(II,JJ,K) = CS%kappa_seed
    enddo

    nzc_max = 0
    do concurrent (JJ=1:JJe, II=1:IIe) &
                 DO_LOCALITY(local(nzc, surface_pres, dz_in_lay, b1, d1, bd1, a_a, a_b, c1_kp1)) &
                 DO_LOCALITY(local(u_n, v_n, T_n, S_n, I, J, iv, jv, k)) &
                 DO_LOCALITY(reduce(max: nzc_max))
      I = IsbB + II - 1 ; J = JsbB + JJ - 1 ; iv = iv0 + II ; jv = jv0 + JJ
      do_col(II,JJ) = (((G%mask2dCu(I,j) + G%mask2dCu(I,j+1)) + &
                        (G%mask2dCv(i,J) + G%mask2dCv(i+1,J))) > 0.0)
      f2_2d(II,JJ) = G%Coriolis2Bu(I,J)

      if (do_col(II,JJ)) then
        ! Store a transposed version of the initial arrays.
        ! Any elimination of massless layers would occur here.
        if (CS%eliminate_massless) then
          nzc = 1
          do k=1,nz
            ! Zero out the thicknesses of all layers, even if they are unused.
            h_lay(II,JJ,k) = 0.0 ; dz_lay(II,JJ,k) = 0.0 ; u0xdz(II,JJ,k) = 0.0 ; v0xdz(II,JJ,k) = 0.0
            T0xdz(II,JJ,k) = 0.0 ; S0xdz(II,JJ,k) = 0.0

            ! Add a new layer if this one has mass.
  !          if ((h_lay(II,JJ,nzc) > 0.0) .and. (h_vrt(iv,jv,k) > dz_massless)) nzc = nzc+1
            if ((k>CS%nkml) .and. (h_lay(II,JJ,nzc) > 0.0) .and. &
                (h_vrt(iv,jv,k) > dz_massless)) nzc = nzc+1

            ! Only merge clusters of massless layers.
  !         if ((h_lay(II,JJ,nzc) > dz_massless) .or. &
  !             ((h_lay(II,JJ,nzc) > 0.0) .and. (h_vrt(iv,jv,k) > dz_massless))) nzc = nzc+1

            kc(II,JJ,k) = nzc
            h_lay(II,JJ,nzc) = h_lay(II,JJ,nzc) + h_vrt(iv,jv,k)
            dz_lay(II,JJ,nzc) = dz_lay(II,JJ,nzc) + dz_vrt(iv,jv,k)
            u0xdz(II,JJ,nzc) = u0xdz(II,JJ,nzc) + u_vrt(iv,jv,k)*h_vrt(iv,jv,k)
            v0xdz(II,JJ,nzc) = v0xdz(II,JJ,nzc) + v_vrt(iv,jv,k)*h_vrt(iv,jv,k)
            if (use_temperature) then
              T0xdz(II,JJ,nzc) = T0xdz(II,JJ,nzc) + T_vrt(iv,jv,k)*h_vrt(iv,jv,k)
              S0xdz(II,JJ,nzc) = S0xdz(II,JJ,nzc) + S_vrt(iv,jv,k)*h_vrt(iv,jv,k)
            else
              T0xdz(II,JJ,nzc) = T0xdz(II,JJ,nzc) + rho_vrt(iv,jv,k)*h_vrt(iv,jv,k)
              S0xdz(II,JJ,nzc) = S0xdz(II,JJ,nzc) + rho_vrt(iv,jv,k)*h_vrt(iv,jv,k)
            endif
          enddo
          kc(II,JJ,nz+1) = nzc+1

          ! Set up Idz as the inverse of layer thicknesses.
          do k=1,nzc
            Idz(II,JJ,k) = 1.0 / h_lay(II,JJ,k)
          enddo

          !   Now determine kf, the fractional weight of interface kc when
          ! interpolating between interfaces kc and kc+1.
          kf(II,JJ,1) = 0.0 ; dz_in_lay = h_vrt(iv,jv,1)
          do k=2,nz
            if (kc(II,JJ,k) > kc(II,JJ,k-1)) then
              kf(II,JJ,k) = 0.0 ; dz_in_lay = h_vrt(iv,jv,k)
            else
              kf(II,JJ,k) = dz_in_lay*Idz(II,JJ,kc(II,JJ,k)) ; dz_in_lay = dz_in_lay + h_vrt(iv,jv,k)
            endif
          enddo
          kf(II,JJ,nz+1) = 0.0
        else
          do k=1,nz
            h_lay(II,JJ,k) = h_vrt(iv,jv,k)
            dz_lay(II,JJ,k) = dz_vrt(iv,jv,k)
            u0xdz(II,JJ,k) = u_vrt(iv,jv,k)*h_lay(II,JJ,k) ; v0xdz(II,JJ,k) = v_vrt(iv,jv,k)*h_lay(II,JJ,k)
          enddo
          if (use_temperature) then
            do k=1,nz
              T0xdz(II,JJ,k) = T_vrt(iv,jv,k)*h_lay(II,JJ,k) ; S0xdz(II,JJ,k) = S_vrt(iv,jv,k)*h_lay(II,JJ,k)
            enddo
          else
            do k=1,nz
              T0xdz(II,JJ,k) = rho_vrt(iv,jv,k)*h_lay(II,JJ,k) ; S0xdz(II,JJ,k) = rho_vrt(iv,jv,k)*h_lay(II,JJ,k)
            enddo
          endif
          nzc = nz
          do k=1,nzc+1
            kc(II,JJ,k) = k
            kf(II,JJ,k) = 0.0
          enddo
        endif

        !   Set up I_dz_int as the inverse of the distance between adjacent layer centers, for
        ! applying the background diffusivity.
        I_dz_int(II,JJ,1) = 2.0 / dz_lay(II,JJ,1)
        do K=2,nzc
          I_dz_int(II,JJ,K) = 2.0 / (dz_lay(II,JJ,K-1) + dz_lay(II,JJ,K))
        enddo
        I_dz_int(II,JJ,nzc+1) = 2.0 / dz_lay(II,JJ,nzc)

        !   Determine the velocities and thermodynamic tracers after eliminating massless layers
        ! and applying a time-step of background diffusion.
        if (nzc > 1) then
          a_b = k0dt*I_dz_int(II,JJ,2)
          b1 = 1.0 / (h_lay(II,JJ,1) + a_b)
          u_n = b1 * u0xdz(II,JJ,1) ; v_n = b1 * v0xdz(II,JJ,1)
          T_n = b1 * T0xdz(II,JJ,1) ; S_n = b1 * S0xdz(II,JJ,1)
          u(II,JJ,1) = u_n ; v(II,JJ,1) = v_n ; T(II,JJ,1) = T_n ; Sal(II,JJ,1) = S_n
          c1(II,JJ,2) = a_b * b1 ; d1 = h_lay(II,JJ,1) * b1 ! = 1 - c1
          do k=2,nzc-1
            a_a = a_b
            bd1 = h_lay(II,JJ,k) + d1*a_a
            a_b = k0dt*I_dz_int(II,JJ,k+1)
            b1 = 1.0 / (bd1 + a_b)
            u_n = b1 * (u0xdz(II,JJ,k) + a_a*u_n) ; u(II,JJ,k) = u_n
            v_n = b1 * (v0xdz(II,JJ,k) + a_a*v_n) ; v(II,JJ,k) = v_n
            T_n = b1 * (T0xdz(II,JJ,k) + a_a*T_n) ; T(II,JJ,k) = T_n
            S_n = b1 * (S0xdz(II,JJ,k) + a_a*S_n) ; Sal(II,JJ,k) = S_n
            c1(II,JJ,k+1) = a_b * b1 ; d1 = bd1 * b1 ! d1 = 1 - c1
          enddo
          ! rho or T and S have insulating boundary conditions, u & v use no-slip
          ! bottom boundary conditions (if kappa0 > 0).
          ! For no-slip bottom boundary conditions
          a_a = a_b
          b1 = 1.0 / ((h_lay(II,JJ,nzc) + d1*a_a) + k0dt*I_dz_int(II,JJ,nzc+1))
          u_n = b1 * (u0xdz(II,JJ,nzc) + a_a*u_n) ; u(II,JJ,nzc) = u_n
          v_n = b1 * (v0xdz(II,JJ,nzc) + a_a*v_n) ; v(II,JJ,nzc) = v_n
          ! For insulating boundary conditions
          b1 = 1.0 / (h_lay(II,JJ,nzc) + d1*a_a)
          T_n = b1 * (T0xdz(II,JJ,nzc) + a_a*T_n) ; T(II,JJ,nzc) = T_n
          S_n = b1 * (S0xdz(II,JJ,nzc) + a_a*S_n) ; Sal(II,JJ,nzc) = S_n
          do k=nzc-1,1,-1
            c1_kp1 = c1(II,JJ,k+1)
            u_n = u(II,JJ,k) + c1_kp1*u_n ; u(II,JJ,k) = u_n
            v_n = v(II,JJ,k) + c1_kp1*v_n ; v(II,JJ,k) = v_n
            T_n = T(II,JJ,k) + c1_kp1*T_n ; T(II,JJ,k) = T_n
            S_n = Sal(II,JJ,k) + c1_kp1*S_n ; Sal(II,JJ,k) = S_n
          enddo
        else
          ! This is correct, but probably unnecessary.
          b1 = 1.0 / (h_lay(II,JJ,1) + k0dt*I_dz_int(II,JJ,2))
          u(II,JJ,1) = b1 * u0xdz(II,JJ,1) ; v(II,JJ,1) = b1 * v0xdz(II,JJ,1)
          b1 = 1.0 / h_lay(II,JJ,1)
          T(II,JJ,1) = b1 * T0xdz(II,JJ,1) ; Sal(II,JJ,1) = b1 * S0xdz(II,JJ,1)
        endif

        ! Get T, S and pressure at the interfaces for calculating dbuoy_dT and dbuoy_dS.
        surface_pres = 0.0
        if (associated(p_surf)) then
          if (CS%psurf_bug) then
            ! This is wrong because it is averaging values from land in some places.
            surface_pres = 0.25 * ((p_surf(i,j) + p_surf(i+1,j+1)) + &
                                   (p_surf(i+1,j) + p_surf(i,j+1)))
          else
            surface_pres = ((G%mask2dT(i,j) * p_surf(i,j) + G%mask2dT(i+1,j+1) * p_surf(i+1,j+1)) + &
                            (G%mask2dT(i+1,j) * p_surf(i+1,j) + G%mask2dT(i,j+1) * p_surf(i,j+1)) ) / &
                           ((G%mask2dT(i,j) + G%mask2dT(i+1,j+1)) + &
                            (G%mask2dT(i+1,j) + G%mask2dT(i,j+1)) + 1.0e-36 )
          endif
        endif
        if (use_temperature) then
          pressure(II,JJ,1) = surface_pres
          do k=2,nzc
            pressure(II,JJ,k) = pressure(II,JJ,k-1) + gR0*h_lay(II,JJ,k-1)
            T_int(II,JJ,k) = 0.5*(T(II,JJ,k-1) + T(II,JJ,k))
            Sal_int(II,JJ,k) = 0.5*(Sal(II,JJ,k-1) + Sal(II,JJ,k))
          enddo
        endif

        ! Save the number of merged layers for the stages below.
        nzc_2d(II,JJ) = nzc
        nzc_max = max( nzc_max, nzc )
      else
        nzc_2d(II,JJ) = 0
      endif ! end if (do_col(II,JJ))
    enddo ! end of the setup loop over the vertex columns

    ! Calculate the thermodynamic coefficients for all of the vertex columns at once.
    if (nzc_max > 0) then
      if (use_temperature) then
        if (GV%Boussinesq .or. GV%semi_Boussinesq) then
          EOSdom(1,1) = 1 ; EOSdom(1,2) = IIe
          EOSdom(2,1) = 1 ; EOSdom(2,2) = JJe
          EOSdom(3,1) = 2 ; EOSdom(3,2) = nzc_max
          call calculate_density_derivs(T_int, Sal_int, pressure, dbuoy_dT, dbuoy_dS, &
                                        tv%eqn_of_state, EOSdom, scale=-g_R0 )
        else
          ! These should perhaps be combined into a single call to calculate the thermal expansion
          ! and haline contraction coefficients?
          !$omp target update from(T_int, Sal_int, pressure, nzc_2d)
          do JJ=1,JJe ; do II=1,IIe
            if (nzc_2d(II,JJ) > 0) then
              nzc = nzc_2d(II,JJ)
              call calculate_specific_vol_derivs(T_int(II,JJ,:), Sal_int(II,JJ,:), pressure(II,JJ,:), &
                                            dSpV_dT(II,JJ,:), dSpV_dS(II,JJ,:), tv%eqn_of_state, (/2,nzc/) )
              call calculate_density(T_int(II,JJ,:), Sal_int(II,JJ,:), pressure(II,JJ,:), &
                                     rho_int(II,JJ,:), tv%eqn_of_state, (/2,nzc/) )
              do K=2,nzc
                dbuoy_dT(II,JJ,K) = GV%g_Earth_Z_T2 * (rho_int(II,JJ,K) * dSpV_dT(II,JJ,K))
                dbuoy_dS(II,JJ,K) = GV%g_Earth_Z_T2 * (rho_int(II,JJ,K) * dSpV_dS(II,JJ,K))
              enddo
            endif
          enddo ; enddo
          !$omp target update to(dbuoy_dT, dbuoy_dS)
        endif
      elseif (GV%Boussinesq .or. GV%semi_Boussinesq) then
        !$omp target update from(nzc_2d)
        do JJ=1,JJe ; do II=1,IIe
          if (nzc_2d(II,JJ) > 0) then
            nzc = nzc_2d(II,JJ)
            do K=1,nzc+1 ; dbuoy_dT(II,JJ,K) = -g_R0 ; dbuoy_dS(II,JJ,K) = 0.0 ; enddo
          endif
        enddo ; enddo
        !$omp target update to(dbuoy_dT, dbuoy_dS)
      else
        !$omp target update from(nzc_2d)
        do JJ=1,JJe ; do II=1,IIe
          if (nzc_2d(II,JJ) > 0) then
            nzc = nzc_2d(II,JJ)
            do K=1,nzc+1 ; dbuoy_dS(II,JJ,K) = 0.0 ; enddo
            dbuoy_dT(II,JJ,1) = -GV%g_Earth_Z_T2 / GV%Rlay(1)
            do K=2,nzc
              dbuoy_dT(II,JJ,K) = -GV%g_Earth_Z_T2 / (0.5*(GV%Rlay(k-1) + GV%Rlay(k)))
            enddo
            dbuoy_dT(II,JJ,nzc+1) = -GV%g_Earth_Z_T2 / GV%Rlay(nzc)
          endif
        enddo ; enddo
        !$omp target update to(dbuoy_dT, dbuoy_dS)
      endif
    endif

  !---------------------------------------
  ! Work on each column.
  !---------------------------------------
    call kappa_shear_block(kappa, tke, dt, nzc_2d, f2_2d, do_col, dbuoy_dT, dbuoy_dS, h_lay, dz_lay, &
                           I_dz_int, kappa_avg, u, v, T, Sal, tke_avg, N2_init, S2_init, N2_mean, S2_mean, &
                           CS, GV, US, nIIB, nJJB, IIe, JJe, nzc_max)

    do concurrent( JJ=1:JJe, II=1:IIe ) DO_LOCALITY(local(nzc, I, J))
      I = IsbB + II - 1 ; J = JsbB + JJ - 1
      if (do_col(II,JJ)) then
        nzc = nzc_2d(II,JJ)

      ! Extrapolate from the vertically reduced grid back to the original layers.
        if (nz == nzc) then
          do K=1,nz+1
            kappa_full(II,JJ,K) = kappa_avg(II,JJ,K)
            if (CS%all_layer_TKE_bug) then
              tke_full(II,JJ,K) = tke(II,JJ,K)
            else
              tke_full(II,JJ,K) = tke_avg(II,JJ,K)
            endif
          enddo
          if (CS%id_N2_mean>0) then ; do K=1,nz+1
            diag_N2_mean(I,J,K) = N2_mean(II,JJ,K)
          enddo ; endif
          if (CS%id_S2_mean>0) then ; do K=1,nz+1
            diag_S2_mean(I,J,K) = S2_mean(II,JJ,K)
          enddo ; endif
          if ((CS%id_N2_init>0) .or. CS%debug) then ; do K=1,nz+1
            diag_N2_init(I,J,K) = N2_init(II,JJ,K)
          enddo ; endif
          if ((CS%id_S2_init>0) .or. CS%debug) then ; do K=1,nz+1
            diag_S2_init(I,J,K) = S2_init(II,JJ,K)
          enddo ; endif
        else
          do K=1,nz+1
            if (kf(II,JJ,K) == 0.0) then
              kappa_full(II,JJ,K) = kappa_avg(II,JJ,kc(II,JJ,K))
              tke_full(II,JJ,K) = tke_avg(II,JJ,kc(II,JJ,K))
            else
              kappa_full(II,JJ,K) = (1.0-kf(II,JJ,K)) * kappa_avg(II,JJ,kc(II,JJ,K)) + &
                                  kf(II,JJ,K) * kappa_avg(II,JJ,kc(II,JJ,K)+1)
              tke_full(II,JJ,K) = (1.0-kf(II,JJ,K)) * tke_avg(II,JJ,kc(II,JJ,K)) + &
                                kf(II,JJ,K) * tke_avg(II,JJ,kc(II,JJ,K)+1)
            endif
          enddo
          if ((CS%id_N2_mean>0) .or. (CS%id_S2_mean>0) .or. &
              (CS%id_N2_init>0) .or. (CS%id_S2_init>0) .or. CS%debug) then
            do K=1,nz+1
              if (kf(II,JJ,K) == 0.0) then
                if (CS%id_N2_mean>0) diag_N2_mean(I,J,K) = N2_mean(II,JJ,kc(II,JJ,K))
                if (CS%id_S2_mean>0) diag_S2_mean(I,J,K) = S2_mean(II,JJ,kc(II,JJ,K))
                if ((CS%id_N2_init>0) .or. CS%debug) diag_N2_init(I,J,K) = N2_init(II,JJ,kc(II,JJ,K))
                if ((CS%id_S2_init>0) .or. CS%debug) diag_S2_init(I,J,K) = S2_init(II,JJ,kc(II,JJ,K))
              else
                if (CS%id_N2_mean>0) &
                  diag_N2_mean(I,J,K) = (1.0-kf(II,JJ,K)) * N2_mean(II,JJ,kc(II,JJ,K)) + &
                                        kf(II,JJ,K) * N2_mean(II,JJ,kc(II,JJ,K)+1)
                if (CS%id_S2_mean>0) &
                  diag_S2_mean(I,J,K) = (1.0-kf(II,JJ,K)) * S2_mean(II,JJ,kc(II,JJ,K)) + &
                                        kf(II,JJ,K) * S2_mean(II,JJ,kc(II,JJ,K)+1)
                if ((CS%id_N2_init>0) .or. CS%debug) &
                  diag_N2_init(I,J,K) = (1.0-kf(II,JJ,K)) * N2_init(II,JJ,kc(II,JJ,K)) + &
                                        kf(II,JJ,K) * N2_init(II,JJ,kc(II,JJ,K)+1)
                if ((CS%id_S2_init>0) .or. CS%debug) &
                  diag_S2_init(I,J,K) = (1.0-kf(II,JJ,K)) * S2_init(II,JJ,kc(II,JJ,K)) + &
                                        kf(II,JJ,K) * S2_init(II,JJ,kc(II,JJ,K)+1)
              endif
            enddo
          endif
        endif
      else  ! Land points.
        do K=1,nz+1
          kappa_full(II,JJ,K) = 0.0 ; tke_full(II,JJ,K) = 0.0
        enddo
      endif
    enddo ! end of the column I- and J-loops

    ! Store the results for restarts or interpolation back to tracer points.
    if (CS%VS_viscosity_bug) then
      do concurrent( K=1:nz+1, JJ=1:JJe, II=1:IIe ) DO_LOCALITY(local(I, J))
        I = IsbB + II - 1 ; J = JsbB + JJ - 1
        kappa_vertex(I,J,K) = kappa_full(II,JJ,K)
        tke_io(I,J,K) = G%mask2dBu(I,J) * tke_full(II,JJ,K)
        kv_io(I,J,K) = ( G%mask2dBu(I,J) * kappa_vertex(I,J,K) ) * Prandtl_turb
      enddo
    else
      do concurrent( K=1:nz+1, JJ=1:JJe, II=1:IIe ) DO_LOCALITY(local(I, J))
        I = IsbB + II - 1 ; J = JsbB + JJ - 1
        kappa_vertex(I,J,K) = kappa_full(II,JJ,K)
        tke_io(I,J,K) = tke_full(II,JJ,K)
        kv_io(I,J,K) = kappa_vertex(I,J,K) * Prandtl_turb
      enddo
    endif
  enddo ; enddo ! end of the i- and j-block loops

  ! Set the diffusivities in tracer columns from the values at vertices.
  ! The turbulent length scales (and hence turbulent diffusivity) always go to 0 at the top and bottom.
  if (CS%VS_ThicknessMean) then
    do concurrent( j=G%jsc:G%jec, i=G%isc:G%iec )
      kappa_io(i,j,1) = 0.0
      kappa_io(i,j,nz+1) = 0.0
    enddo
    ! This conversion factor is required to allow for arbitrary fractional powers of the diffusivities.
    mks_to_HZ_T = 1.0 /  GV%HZ_T_to_MKS

    ! The vertex thicknesses were found for the whole domain above, so this needs no blocks.
    if (CS%VS_GeometricMean) then
      do concurrent( K=2:nz, J=G%jsc:G%jec, I=G%isc:G%iec ) &
                   DO_LOCALITY(local(h_SW, h_NE, h_NW, h_SE, I_htot))
        h_SW = 0.5 * (h_vrt(I-IsB,J-JsB,k) + h_vrt(I-IsB,J-JsB,k-1))
        h_NE = 0.5 * (h_vrt(I-IsB+1,J-JsB+1,k) + h_vrt(I-IsB+1,J-JsB+1,k-1))
        h_NW = 0.5 * (h_vrt(I-IsB,J-JsB+1,k) + h_vrt(I-IsB,J-JsB+1,k-1))
        h_SE = 0.5 * (h_vrt(I-IsB+1,J-JsB,k) + h_vrt(I-IsB+1,J-JsB,k-1))
        if ((h_SW + h_NE) + (h_NW + h_SE) > 0.0) then
          !  The geometric mean is zero if any component is zero, hence the need to use a floor
          !  on the value of kappa_trunc in regions on boundaries of shear zones.
          I_htot = 1.0 / ((h_SW + h_NE) + (h_NW + h_SE))
          kappa_io(i,j,K) = G%mask2dT(i,j) * mks_to_HZ_T * &
                          ( ((GV%HZ_T_to_MKS * max(kappa_vertex(I-1,J-1,K), CS%VS_GeoMean_Kdmin))**(h_SW*I_htot) * &
                             (GV%HZ_T_to_MKS * max(kappa_vertex(I,J,K), CS%VS_GeoMean_Kdmin))**(h_NE*I_htot)) * &
                            ((GV%HZ_T_to_MKS * max(kappa_vertex(I-1,J,K), CS%VS_GeoMean_Kdmin))**(h_NW*I_htot) * &
                             (GV%HZ_T_to_MKS * max(kappa_vertex(I,J-1,K), CS%VS_GeoMean_Kdmin))**(h_SE*I_htot)) )
        else
          ! If all points have zero thickness, the thickness-weighted geometric mean is undefined, so use
          ! the non-thickness weighted geometric mean instead.
          kappa_io(i,j,K) = G%mask2dT(i,j) * sqrt(sqrt( &
            (max(kappa_vertex(I-1,J-1,K),CS%VS_GeoMean_Kdmin) * max(kappa_vertex(I,J,K),CS%VS_GeoMean_Kdmin)) * &
            (max(kappa_vertex(I-1,J,K),CS%VS_GeoMean_Kdmin) * max(kappa_vertex(I,J-1,K),CS%VS_GeoMean_Kdmin)) ))
        endif
      enddo
    else   ! Use thickness-weighted arithmetic mean diffusivities.
      do concurrent( K=2:nz, J=G%jsc:G%jec, I=G%isc:G%iec ) &
                   DO_LOCALITY(local(h_SW, h_NE, h_NW, h_SE, I_htot))
        h_SW = 0.5 * (h_vrt(I-IsB,J-JsB,k) + h_vrt(I-IsB,J-JsB,k-1))
        h_NE = 0.5 * (h_vrt(I-IsB+1,J-JsB+1,k) + h_vrt(I-IsB+1,J-JsB+1,k-1))
        h_NW = 0.5 * (h_vrt(I-IsB,J-JsB+1,k) + h_vrt(I-IsB,J-JsB+1,k-1))
        h_SE = 0.5 * (h_vrt(I-IsB+1,J-JsB,k) + h_vrt(I-IsB+1,J-JsB,k-1))
        ! The following expression is a thickness weighted arithmetic mean at tracer points:
        I_htot = 1.0 / (((h_SW + h_NE) + (h_NW + h_SE)) + GV%H_subroundoff)
        kappa_io(i,j,K) = G%mask2dT(i,j) * &
          (((kappa_vertex(I-1,J-1,K)*h_SW) + (kappa_vertex(I,J,K)*h_NE)) + &
           ((kappa_vertex(I-1,J,K)*h_NW) + (kappa_vertex(I,J-1,K)*h_SE))) * I_htot
      enddo
    endif
  elseif (CS%VS_GeometricMean) then   ! The geometric mean diffusivities are not thickness weighted.
    do concurrent( K=1:nz+1, j=G%jsc:G%jec, i=G%isc:G%iec )
      if ((K == 1) .or. (K == nz+1)) then
        kappa_io(i,j,K) = 0.0
      else
        kappa_io(i,j,K) = G%mask2dT(i,j) * sqrt(sqrt( &
              (max(kappa_vertex(I-1,J-1,K),CS%VS_GeoMean_Kdmin) * max(kappa_vertex(I,J,K),CS%VS_GeoMean_Kdmin)) * &
              (max(kappa_vertex(I-1,J,K),CS%VS_GeoMean_Kdmin) * max(kappa_vertex(I,J-1,K),CS%VS_GeoMean_Kdmin)) ))
      endif
    enddo
  else   ! Use a non-thickness weighted arithmetic mean.
    do concurrent( K=1:nz+1, j=G%jsc:G%jec, i=G%isc:G%iec )
      if ((K == 1) .or. (K == nz+1)) then
        kappa_io(i,j,K) = 0.0
      else
        kappa_io(i,j,K) = G%mask2dT(i,j) * 0.25 * &
                         ((kappa_vertex(I-1,J-1,K) + kappa_vertex(I,J,K)) + &
                          (kappa_vertex(I-1,J,K) + kappa_vertex(I,J-1,K)))
      endif
    enddo
  endif

  !   The checksums and the diagnostics below all read host memory, so anything they touch has to
  ! be brought back first.  kappa_io, tke_io and kv_io are the caller's, and are still device
  ! resident here; the caller copies them back after this routine returns.
  if (CS%debug) then
    !$omp target update from( diag_N2_init, diag_S2_init, kappa_io, tke_io )
    call Bchksum(diag_N2_init, "shear_vertex N2_init", G%HI, unscale=US%s_to_T**2)
    call Bchksum(diag_S2_init, "shear_vertex S2_init", G%HI, unscale=US%s_to_T**2)
    call hchksum(kappa_io, "kappa", G%HI, unscale=GV%HZ_T_to_m2_s)
    call Bchksum(tke_io, "tke", G%HI, unscale=US%Z_to_m**2*US%s_to_T**2)
  endif

  if (CS%id_Kd_shear > 0) then
    !$omp target update from( kappa_io )
    call post_data(CS%id_Kd_shear, kappa_io, CS%diag)
  endif
  if (CS%id_TKE > 0) then
    !$omp target update from( tke_io )
    call post_data(CS%id_TKE, tke_io, CS%diag)
  endif
  if (CS%id_Kd_vertex > 0) then
    !$omp target update from( kappa_vertex )
    call post_data(CS%id_Kd_vertex, kappa_vertex, CS%diag)
  endif
  if (CS%id_N2_init > 0) then
    !$omp target update from( diag_N2_init )
    call post_data(CS%id_N2_init, diag_N2_init, CS%diag)
  endif
  if (CS%id_S2_init > 0) then
    !$omp target update from( diag_S2_init )
    call post_data(CS%id_S2_init, diag_S2_init, CS%diag)
  endif
  if (CS%id_N2_mean > 0) then
    !$omp target update from( diag_N2_mean )
    call post_data(CS%id_N2_mean, diag_N2_mean, CS%diag)
  endif
  if (CS%id_S2_mean > 0) then
    !$omp target update from( diag_S2_mean )
    call post_data(CS%id_S2_mean, diag_S2_mean, CS%diag)
  endif

  !$omp target exit data map(delete: diag_N2_init, diag_S2_init, diag_N2_mean, diag_S2_mean, &
  !$omp &                            dz_3d, h_at_u, h_at_v, kappa_vertex, h_vrt, dz_vrt, &
  !$omp &                            u_vrt, v_vrt, T_vrt, S_vrt, rho_vrt, kappa_full, tke_full, &
  !$omp &                            Idz, h_lay, dz_lay, u0xdz, v0xdz, T0xdz, S0xdz, &
  !$omp &                            kappa, tke, kappa_avg, tke_avg, N2_init, S2_init, N2_mean, S2_mean, &
  !$omp &                            I_dz_int, u, v, T, Sal, pressure, T_int, Sal_int, dbuoy_dT, dbuoy_dS, &
  !$omp &                            dSpV_dT, dSpV_dS, rho_int, c1, kc, kf, nzc_2d, f2_2d, do_col)

end subroutine Calc_kappa_shear_vertex


!> This subroutine calculates shear-driven diffusivity and TKE in the columns of a block using
!! a single unified CPU+GPU code path.  When the block spans the full domain (niblock == 0 and
!! njblock == 0, the GPU default), all columns execute together in one offloaded kernel backed by
!! block-sized arrays.  When cache-blocking is enabled (the CPU default), each active column runs
!! through the exact same solver with (1, 1, nz+1) local arrays so all iterative work arrays are
!! unit-stride and stay resident in L1 cache.
subroutine kappa_shear_block(kappa, tke, dt, nzc, f2, do_col, dbuoy_dT, dbuoy_dS, hlay, dz_lay, I_dz_int, &
                             kappa_avg, u, v, T, Sal, tke_avg, N2_init, S2_init, N2_mean, S2_mean, &
                             CS, GV, US, nib, njb, iie_blk, jje_blk, nzc_max)
  type(verticalGrid_type), intent(in) :: GV  !< The ocean's vertical grid structure.
  type(unit_scale_type),   intent(in) :: US  !< A dimensional unit scaling type
  type(Kappa_shear_CS),    intent(in) :: CS  !< The control structure returned by a previous call to
                                             !! kappa_shear_init.
  integer, intent(in) :: nib !< The first dimension of the block-sized arrays
  integer, intent(in) :: njb !< The second dimension of the block-sized arrays
  integer, intent(in) :: iie_blk !< The number of columns of the block to work on in the first dimension
  integer, intent(in) :: jje_blk !< The number of columns of the block to work on in the second dimension
  integer, intent(in) :: nzc_max !< The largest number of active layers in any column of the block
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(inout) :: kappa    !< The time-weighted average of kappa [H Z T-1 ~> m2 s-1 or Pa s]
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(inout) :: tke      !< The Turbulent Kinetic Energy per unit mass at
                                          !! an interface [Z2 T-2 ~> m2 s-2].
  real,         intent(in)    :: dt       !< Time increment [T ~> s].
  integer, dimension(nib,njb), &
                intent(in)    :: nzc      !< The number of active layers in each column.
  real, dimension(nib,njb), &
                intent(in)    :: f2       !< The square of the Coriolis parameter of each column [T-2 ~> s-2].
  logical, dimension(nib,njb), &
                intent(in)    :: do_col   !< True for the columns of the block to work on
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(in)    :: dbuoy_dT !< The derivative of buoyancy with respect to temperature
                                          !! [H L T-2 ~> m s-2 degC-1 or m s-2 kg-1 m2]
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(in)    :: dbuoy_dS !< The derivative of buoyancy with respect to salinity
                                          !! [H L T-2 ~> m s-2 ppt-1 or m s-2 kg-1 m2]
  real, dimension(nib,njb,SZK_(GV)), &
                intent(in)    :: hlay     !< The layer thickness [H ~> m or kg m-2]
  real, dimension(nib,njb,SZK_(GV)), &
                intent(in)    :: dz_lay   !< The geometric layer thickness in height units [Z ~> m]
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(in)    :: I_dz_int !< The inverse of the distance between velocity & density
                                          !! points above and below an interface [Z-1 ~> m-1].
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(inout) :: kappa_avg !< The time-weighted average of kappa [H Z T-1 ~> m2 s-1 or Pa s]
  real, dimension(nib,njb,SZK_(GV)), &
                intent(inout) :: u        !< On entry, the zonal velocity after eliminating massless layers
                                          !! and applying background diffusion; on exit, the projected
                                          !! zonal velocity [L T-1 ~> m s-1]
  real, dimension(nib,njb,SZK_(GV)), &
                intent(inout) :: v        !< On entry, the meridional velocity after eliminating massless
                                          !! layers and applying background diffusion; on exit, the
                                          !! projected meridional velocity [L T-1 ~> m s-1]
  real, dimension(nib,njb,SZK_(GV)), &
                intent(inout) :: T        !< On entry, the temperature after eliminating massless layers
                                          !! and applying background diffusion; on exit, the projected
                                          !! temperature [C ~> degC]
  real, dimension(nib,njb,SZK_(GV)), &
                intent(inout) :: Sal      !< On entry, the salinity after eliminating massless layers
                                          !! and applying background diffusion; on exit, the projected
                                          !! salinity [S ~> ppt]
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(inout) :: tke_avg  !< The time-weighted average of TKE [Z2 T-2 ~> m2 s-2].
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(inout) :: N2_init  !< The initial value of N2 [T-2 ~> s-2].
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(inout) :: S2_init  !< The initial value of S2 [T-2 ~> s-2].
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(inout) :: N2_mean  !< The time-weighted average of N2 [T-2 ~> s-2].
  real, dimension(nib,njb,SZK_(GV)+1), &
                intent(inout) :: S2_mean  !< The time-weighted average of S2 [T-2 ~> s-2].

  real, dimension(1,1,SZK_(GV)+1) :: &
    kap_1, tke_1, dTd_1, dSd_1, Idz_1, kavg_1, tavg_1, N2i_1, S2i_1, N2m_1, S2m_1 ! Single-column buffers
  real, dimension(1,1,SZK_(GV)) :: &
    hlay_1, dz_1, u_1, v_1, T_1, S_1 ! Single-column layer buffers
  integer, dimension(1,1) :: nzc_1 ! Single-column active layer count
  real, dimension(1,1) :: f2_1     ! Single-column squared Coriolis parameter [T-2 ~> s-2]
  logical, dimension(1,1) :: doc_1 ! Single-column active mask
  integer :: i0, j0, K, nz_c
  logical :: column_wise ! If true, work on one column at a time, in host code.

  ! There is nothing to do in a block without any columns to work on, such as one that is all land.
  if ((iie_blk < 1) .or. (jje_blk < 1) .or. (nzc_max < 1)) return

#ifdef __NVCOMPILER_OPENMP_GPU
  ! The block arrays are on the device, so the host code below would read stale copies of them.
  column_wise = .false.
#else
  column_wise = (CS%niblock /= 0) .or. (CS%njblock /= 0)
#endif

  if (.not.column_wise) then
    call kappa_shear_subblock(kappa, tke, dt, nzc, f2, do_col, dbuoy_dT, dbuoy_dS, hlay, dz_lay, &
                              I_dz_int, kappa_avg, u, v, T, Sal, tke_avg, N2_init, S2_init, &
                              N2_mean, S2_mean, CS, GV, US, nib, njb, iie_blk, jje_blk, nzc_max)
  else
    doc_1(1,1) = .true.
    do j0=1,jje_blk ; do i0=1,iie_blk
      if (.not.do_col(i0,j0)) cycle
      nz_c = nzc(i0,j0)
      nzc_1(1,1) = nz_c
      f2_1(1,1) = f2(i0,j0)
      do K=1,nz_c
        hlay_1(1,1,K) = hlay(i0,j0,K)
        dz_1(1,1,K) = dz_lay(i0,j0,K)
        u_1(1,1,K) = u(i0,j0,K)
        v_1(1,1,K) = v(i0,j0,K)
        T_1(1,1,K) = T(i0,j0,K)
        S_1(1,1,K) = Sal(i0,j0,K)
      enddo
      do K=1,nz_c+1
        kap_1(1,1,K) = kappa(i0,j0,K)
        tke_1(1,1,K) = tke(i0,j0,K)
        dTd_1(1,1,K) = dbuoy_dT(i0,j0,K)
        dSd_1(1,1,K) = dbuoy_dS(i0,j0,K)
        Idz_1(1,1,K) = I_dz_int(i0,j0,K)
      enddo
      call kappa_shear_subblock(kap_1, tke_1, dt, nzc_1, f2_1, doc_1, dTd_1, dSd_1, hlay_1, dz_1, &
                                Idz_1, kavg_1, u_1, v_1, T_1, S_1, tavg_1, N2i_1, S2i_1, &
                                N2m_1, S2m_1, CS, GV, US, 1, 1, 1, 1, nz_c)
      do K=1,nz_c+1
        kappa_avg(i0,j0,K) = kavg_1(1,1,K)
        tke_avg(i0,j0,K) = tavg_1(1,1,K)
      enddo
      if (CS%all_layer_TKE_bug) then
        do K=1,nz_c+1 ; tke(i0,j0,K) = tke_1(1,1,K) ; enddo
      endif
      if ((CS%id_N2_init > 0) .or. CS%debug) then
        do K=1,nz_c+1 ; N2_init(i0,j0,K) = N2i_1(1,1,K) ; enddo
      endif
      if ((CS%id_S2_init > 0) .or. CS%debug) then
        do K=1,nz_c+1 ; S2_init(i0,j0,K) = S2i_1(1,1,K) ; enddo
      endif
      if (CS%id_N2_mean > 0) then
        do K=1,nz_c+1 ; N2_mean(i0,j0,K) = N2m_1(1,1,K) ; enddo
      endif
      if (CS%id_S2_mean > 0) then
        do K=1,nz_c+1 ; S2_mean(i0,j0,K) = S2m_1(1,1,K) ; enddo
      endif
    enddo ; enddo
  endif

end subroutine kappa_shear_block

!> Unified CPU+GPU sub-block solver for shear-driven diffusivity and TKE.
subroutine kappa_shear_subblock(kappa, tke, dt, nzc_2d, f2, do_col, dbuoy_dT, dbuoy_dS, hlay, dz_lay, I_dz_int, &
                                kappa_avg, u, v, T, Sal, tke_avg, N2_init, S2_init, N2_mean, S2_mean, &
                                CS, GV, US, nib, njb, ni_s, nj_s, nzc_max)
  type(verticalGrid_type), intent(in) :: GV  !< The ocean's vertical grid structure.
  type(unit_scale_type),   intent(in) :: US  !< A dimensional unit scaling type
  type(Kappa_shear_CS),    intent(in) :: CS  !< Control structure for this module.
  integer, intent(in) :: nib     !< First dimension of the caller's block arrays
  integer, intent(in) :: njb     !< Second dimension of the caller's block arrays
  integer, intent(in) :: ni_s    !< Width of this sub-block (1 on CPU, full domain on GPU)
  integer, intent(in) :: nj_s    !< Height of this sub-block (1 on CPU, full domain on GPU)
  integer, intent(in) :: nzc_max !< Maximum active layers in this sub-block
  real, dimension(nib,njb,SZK_(GV)+1), intent(inout) :: kappa    !< Diffusivity [H Z T-1]
  real, dimension(nib,njb,SZK_(GV)+1), intent(inout) :: tke      !< TKE [Z2 T-2]
  real,                                intent(in)    :: dt       !< Time increment [T]
  integer, dimension(nib,njb),         intent(in)    :: nzc_2d      !< Active layers per column
  real, dimension(nib,njb),            intent(in)    :: f2       !< Coriolis parameter squared [T-2]
  logical, dimension(nib,njb),         intent(in)    :: do_col   !< Active column mask
  real, dimension(nib,njb,SZK_(GV)+1), intent(in)    :: dbuoy_dT !< Buoyancy derivative wrt T
  real, dimension(nib,njb,SZK_(GV)+1), intent(in)    :: dbuoy_dS !< Buoyancy derivative wrt S
  real, dimension(nib,njb,SZK_(GV)),   intent(in)    :: hlay     !< Layer thickness [H]
  real, dimension(nib,njb,SZK_(GV)),   intent(in)    :: dz_lay   !< Geometric layer thickness [Z]
  real, dimension(nib,njb,SZK_(GV)+1), intent(in)    :: I_dz_int !< Inverse layer-center spacing [Z-1]
  real, dimension(nib,njb,SZK_(GV)+1), intent(inout) :: kappa_avg !< Time-averaged kappa [H Z T-1]
  real, dimension(nib,njb,SZK_(GV)),   intent(inout) :: u        !< Zonal velocity [L T-1]
  real, dimension(nib,njb,SZK_(GV)),   intent(inout) :: v        !< Meridional velocity [L T-1]
  real, dimension(nib,njb,SZK_(GV)),   intent(inout) :: T        !< Temperature [C]
  real, dimension(nib,njb,SZK_(GV)),   intent(inout) :: Sal      !< Salinity [S]
  real, dimension(nib,njb,SZK_(GV)+1), intent(inout) :: tke_avg  !< Time-averaged TKE [Z2 T-2]
  real, dimension(nib,njb,SZK_(GV)+1), intent(inout) :: N2_init  !< Initial N2 [T-2]
  real, dimension(nib,njb,SZK_(GV)+1), intent(inout) :: S2_init  !< Initial S2 [T-2]
  real, dimension(nib,njb,SZK_(GV)+1), intent(inout) :: N2_mean  !< Time-averaged N2 [T-2]
  real, dimension(nib,njb,SZK_(GV)+1), intent(inout) :: S2_mean  !< Time-averaged S2 [T-2]

  ! Local variables
  real, dimension(nib,njb,SZK_(GV)) :: &
    Idz, &      ! The inverse of the distance between TKE points [Z-1 ~> m-1].
    u_test, v_test, & ! Temporary velocities [L T-1 ~> m s-1].
    T_test, S_test ! Temporary temperatures [C ~> degC] and salinities [S ~> ppt].

  real, dimension(nib,njb,SZK_(GV)+1) :: &
    N2, &       ! The squared buoyancy frequency at an interface [T-2 ~> s-2].
    h_Int, &    ! The extent of a finite-volume space surrounding an interface,
                ! as used in calculating kappa and TKE [H ~> m or kg m-2]
    dz_Int, &   ! The vertical distance with the space surrounding an interface,
                ! as used in calculating kappa and TKE [Z ~> m]
    dz_h_Int, & ! The ratio of the vertical distances to the thickness around an
                ! interface [Z H-1 ~> nondim or m3 kg-1].  In non-Boussinesq mode
                ! this is the specific volume, otherwise it is a scaling factor.
    S2, &       ! The squared shear at an interface [T-2 ~> s-2].
    c1, &       ! c1 is used in the tridiagonal (and similar) solvers [nondim].
    k_src, &    ! The shear-dependent source term in the kappa equation [T-1 ~> s-1]
    kappa_mid, & ! The average of the initial and predictor estimates of kappa [H Z T-1 ~> m2 s-1 or Pa s]
    tke_pred, & ! The value of TKE from a predictor step [Z2 T-2 ~> m2 s-2].
    kappa_pred, & ! The value of kappa from a predictor step [H Z T-1 ~> m2 s-1 or Pa s]
    I_L2_bdry, &   ! The inverse of the square of twice the harmonic mean
                   ! distance to the top and bottom boundaries [H-1 Z-1 ~> m-2 or m kg-1].
    K_Q, &         ! Diffusivity divided by TKE [H T Z-1 ~> s or kg s m-3]
    K_Q_tmp, &     ! A temporary copy of diffusivity divided by TKE [H T Z-1 ~> s or kg s m-3]
    local_src_avg, & ! The time-integral of the local source [nondim]
    tol_min, & ! Minimum tolerated ksrc for the corrector step [T-1 ~> s-1].
    tol_max, & ! Maximum tolerated ksrc for the corrector step [T-1 ~> s-1].
    tol_chg, & ! The tolerated kappa change integrated over a timestep [nondim].
    dist_from_top, &  ! The distance from the top surface [Z ~> m].
    h_from_top, & ! The total thickness above an interface [H ~> m or kg m-2]
    local_src     ! The sum of all sources of kappa, including k_src and
                  ! sources from the elliptic term [T-1 ~> s-1]

  real :: dist_from_bot ! The distance from the bottom surface [Z ~> m].
  real :: h_from_bot    ! The total thickness below and interface [H ~> m or kg m-2]
  real :: b1            ! The inverse of the pivot in the tridiagonal equations [H-1 ~> m-1 or m2 kg-1].
  real :: bd1           ! A term in the denominator of b1 [H ~> m or kg m-2].
  real :: d1            ! 1 - c1 in the tridiagonal equations [nondim]
  real :: Norm          ! A factor that normalizes two weights to 1 [H-2 ~> m-2 or m4 kg-2].
  real :: tol_dksrc     ! Tolerance for the change in the kappa source within an iteration
                        ! relative to the local source [nondim].  This must be greater than 1.
  real :: tol2          ! The tolerance for the change in the kappa source within an iteration
                        ! relative to the average local source over previous iterations [nondim].
  real :: tol_dksrc_low ! The tolerance for the fractional decrease in ksrc
                        ! within an iteration [nondim].  0 < tol_dksrc_low < 1.
  real :: Ri_crit       !   The critical shear Richardson number for shear-
                        ! driven mixing [nondim]. The theoretical value is 0.25.
  real :: dt_rem        !   The remaining time to advance the solution [T ~> s].
  real :: dt_now        !   The time step used in the current iteration [T ~> s].
  real :: dt_wt         !   The fractional weight of the current iteration [nondim].
  real :: dt_test       !   A time-step that is being tested for whether it
                        ! gives acceptably small changes in k_src [T ~> s].
  real :: Idtt          !   Idtt = 1 / dt_test [T-1 ~> s-1].
  real :: dt_inc        !   An increment to dt_test that is being tested [T ~> s].
  real :: wt_a          ! The fraction of a layer thickness identified with the interface
                        ! above a layer [nondim]
  real :: wt_b          ! The fraction of a layer thickness identified with the interface
                        ! below a layer [nondim]
  real :: k0dt          ! The background diffusivity times the timestep [H Z ~> m2 or kg m-1].
  real :: I_lz_rescale_sqr ! The inverse of a rescaling factor for L2_bdry (Lz) squared [nondim].
  logical :: valid_dt   ! If true, all levels so far exhibit acceptably small changes in k_src.
  integer :: dt_refinements ! The number of 2-fold refinements that will be used
                           ! to estimate the maximum permitted time step.  I.e.,
                           ! the resolution is 1/2^dt_refinements.

  real :: a_a, a_b      ! Tridiagonal coupling coefficients [H ~> m or kg m-2]
  real :: b1nz_0        ! Tridiagonal variables [H-1 ~> m-1 or m2 kg-1]

  real, dimension(nib,njb,SZK_(GV)+1) :: &
    dK, &         ! The change in kappa [H Z T-1 ~> m2 s-1 or Pa s].
    dQ, &         ! The change in TKE [Z2 T-2 ~> m2 s-2].
    cQ, cK, &     ! cQ and cK are the upward influences in the tridiagonal and
                  ! hexadiagonal solvers for the TKE and kappa equations [nondim].
    I_Ld2, &      ! 1/Ld^2, where Ld is the effective decay length scale for kappa [H-1 Z-1 ~> m-2 or m kg-1]
    TKE_decay, &  ! The local TKE decay rate [T-1 ~> s-1].
    dQmdK, &      ! With Newton's method the change in dQ(k-1) due to dK(k) [Z T H-1 ~> s or m3 s kg-1]
    dKdQ, &       ! With Newton's method the change in dK(k) due to dQ(k) [H Z-1 T-1 ~> s-1 or kg m-3 s-1]
    e1            ! The fractional change in a layer TKE due to a change in the
                  ! TKE of the layer above when all the kappas below are 0 [nondim].
                  ! e1 is nondimensional, and 0 < e1 < 1.
  real :: tke_src       ! The net source of TKE due to mixing against the shear and stratification
                        ! [Z2 T-3 ~> m2 s-3] or [H Z T-3 ~> m2 s-3 or kg m-1 s-3].
                        ! (For convenience, a term involving the non-dissipation of q0 is also included here.)
  ! In the vertical loops of the solvers, the values that a level needs are read into the scalars below (and
  ! into N2_k, S2_k, dzh_k and the like) before anything is stored.  This lets compilers group the reads, which
  ! is much faster on GPUs.
  real :: I_L2_k        ! I_L2_bdry at interface K [H-1 Z-1 ~> m-2 or m kg-1]
  real :: K_src_k       ! k_src at interface K [T-1 ~> s-1]
  real :: K_Q_k         ! K_Q at interface K [H T Z-1 ~> s or kg s m-3]
  real :: dz_k          ! dz_Int at interface K [Z ~> m]
  real :: dQmdK_k, dQmdK_kp1 ! dQmdK at interfaces K and K+1 [Z T H-1 ~> s or m3 s kg-1]
  real :: cQ_k, cQ_kp1  ! cQ at interfaces K and K+1 [nondim]
  real :: cK_k          ! cK at interface K [nondim]
  real :: dQ_old        ! dQ at interface K before it is updated [Z2 T-2 ~> m2 s-2]
  real :: dK_old        ! dK at interface K before it is updated [H Z T-1 ~> m2 s-1 or Pa s]
  real :: tke_old       ! tke_pred at interface K before it is updated [Z2 T-2 ~> m2 s-2]
  real :: kap_old       ! kappa_pred at interface K before it is updated [H Z T-1 ~> m2 s-1 or Pa s]
  real :: u_old, v_old  ! The velocities of layer k before they are updated [L T-1 ~> m s-1]
  real :: T_old         ! The temperature of layer k before it is updated [C ~> degC]
  real :: S_old         ! The salinity of layer k before it is updated [S ~> ppt]
  real :: dbdT_k        ! dbuoy_dT at interface K+1 [Z T-2 C-1 ~> m s-2 degC-1]
  real :: dbdS_k        ! dbuoy_dS at interface K+1 [Z T-2 S-1 ~> m s-2 ppt-1]
  real :: bQ            ! The inverse of the pivot in the tridiagonal equations [T H-1 ~> s m-1 or m2 s kg-1]
  real :: bK            ! The inverse of the pivot in the tridiagonal equations [Z-1 ~> m-1].
  real :: bQd1          ! A term in the denominator of bQ [H T-1 ~> m s-1 or kg m-2 s-1]
  real :: bKd1          ! A term in the denominator of bK [Z ~> m].
  real :: cQcomp, cKcomp ! 1 - cQ or 1 - cK in the tridiagonal equations [nondim].
  real :: c_s2          !   The coefficient for the decay of TKE due to
                        ! shear (i.e. proportional to |S|*tke) [nondim].
  real :: c_n2          !   The coefficient for the decay of TKE due to
                        ! stratification (i.e. proportional to N*tke) [nondim].
  real :: q0            !   The background level of TKE [Z2 T-2 ~> m2 s-2].
  real :: Ilambda2      ! 1.0 / CS%lambda**2 [nondim]
  real :: TKE_min       !   The minimum value of shear-driven TKE that can be
                        ! solved for [Z2 T-2 ~> m2 s-2].
  real :: kappa0        ! The background diapycnal diffusivity [H Z T-1 ~> m2 s-1 or Pa s]
  real :: kappa_trunc   ! Diffusivities smaller than this are rounded to 0 [H Z T-1 ~> m2 s-1 or Pa s]

  real :: eden1, eden2  ! Variables used in calculating e1 [H Z-2 ~> m-1 or kg m-4]
  real :: I_eden        ! The inverse of the denominator in e1 [Z2 H-1 ~> m or m4 kg-1]
  real :: ome           ! Variables used in calculating e1 [nondim]
  real :: diffusive_src ! The diffusive source in the kappa equation [H T-1 ~> m s-1 or kg m-2 s-1]
  real :: chg_by_k0     ! The value of k_src that leads to an increase of
                        ! kappa_0 if only the diffusive term is a sink [T-1 ~> s-1]

  real :: kappa_mean    ! A mean value of kappa [H Z T-1 ~> m2 s-1 or Pa s]
  real :: Newton_test   ! The value of relative error that will cause the next
                        ! iteration to use Newton's method [nondim].
  ! Temporary variables used in the Newton's method iterations.
  real :: decay_term_k  ! The decay term in the diffusivity equation [Z-1 ~> m-1]
  real :: decay_term_Q  ! The decay term in the TKE equation - proportional to [H Z-1 T-1 ~> s-1 or kg m-3 s-1]
  real :: I_Q           ! The inverse of TKE [T2 Z-2 ~> s2 m-2]
  real :: kap_src       ! A source term in the kappa equation [H T-1 ~> m s-1 or kg m-2 s-1]
  real :: v1            ! A temporary variable proportional to [H Z-1 T-1 ~> s-1 or kg m-3 s-1]
  real :: v2            ! A temporary variable in [Z T-2 ~> m s-2]
  real :: tol_err       ! The tolerance for max_err that determines when to
                        ! stop iterating [nondim].
  real :: Newton_err    ! The tolerance for max_err that determines when to
                        ! start using Newton's method [nondim].  Empirically, an initial
                        ! value of about 0.2 seems to be most efficient.
  real, parameter :: roundoff = 1.0e-16 ! A negligible fractional change in TKE [nondim].
                        ! This could be larger but performance gains are small.
  logical, parameter :: tke_noflux_bottom_BC = .false. ! Bottom BC flag for TKE equations
  logical, parameter :: tke_noflux_top_BC = .false.    ! Top BC flag for TKE equations
  logical :: do_Newton, abort_Newton, within_tolerance
  integer :: ks_kappa, ke_kappa, ke_tke   ! The ranges of k-indices that are or
  integer :: ks_kappa_prev, ke_kappa_prev ! were being worked on.

  real :: K_src_test    ! Trial shear-dependent source term [T-1 ~> s-1]
  real :: dt_half       ! Midpoint time step projected for testing [T ~> s]
  real :: kap_k, kap_in ! Interface diffusivity scalars [H Z T-1 ~> m2 s-1 or Pa s]
  real :: u_n, v_n      ! Velocities in adjacent layer [L T-1 ~> m s-1]
  real :: T_n, S_n      ! Temperature [C] and salinity [S] in adjacent layer
  real :: u_k, v_k      ! Velocities in current layer [L T-1 ~> m s-1]
  real :: T_k, S_k      ! Temperature [C] and salinity [S] in current layer
  real :: u_kb, v_kb    ! Projected velocities in layer kb [L T-1 ~> m s-1]
  real :: T_kb, S_kb    ! Projected temperature [C] and salinity [S] in layer kb
  real :: aQ_k, aQ_km1  ! Coupling between adjacent interfaces in TKE equations [H T-1]
  real :: dQdz_k, dQdz_km1 ! Half partial derivative of TKE with depth [Z T-2]
  real :: vel_uf        ! Velocity underflow threshold [L T-1 ~> m s-1]
  real :: shearmix_2    ! 2.0 * CS%Shearmix_rate [nondim]
  real :: fri_curv      ! Local copy of CS%FRi_curvature [nondim]
  real :: L_to_Z        ! Local copy of US%L_to_Z [Z L-1 ~> 1]
  real :: m_to_Z        ! Local copy of US%m_to_Z [Z m-1 ~> 1]
  real :: H_to_Z        ! Local copy of GV%H_to_Z [Z H-1 ~> 1 or m3 kg-1]
  real :: kappa_tol_err ! Local copy of CS%kappa_tol_err [nondim]
  real :: f2_c          ! Column squared Coriolis parameter [T-2 ~> s-2]
  real :: h_k, N2_k, S2_k, dzh_k, td_k ! Cached per-interface scalars
  real :: Idz_km1, Idz_k, Nf_k, I_Ld2_k ! Cached vertical metric & buoyancy scalars
  real :: kap_km1, kap_kp1, tke_km1, tke_k, tke_kp1 ! Cached kappa/TKE neighbors
  real :: dkdq_km1, dkdq_k, cK_kp1, dK_k, dQ_k, dK_kp1, dQ_kp1 ! Cached Newton scalars

  logical :: do_N2_init, do_S2_init ! True if N2_init / S2_init diagnostics are active
  logical :: do_N2_mean, do_S2_mean ! True if N2_mean / S2_mean diagnostics are active
  logical :: dKdQ_bug, restr_tol, is_Bouss ! Hoisted CS/GV control flags
  integer :: max_KS_it, max_RiNo_it, ke_grid ! Hoisted iteration and grid limits
  integer :: max_halvings   ! Maximum time-step halvings in current iteration
  integer :: halve_step, ref_step ! Step counters for time-step halving and refinement
  integer :: nz_max         ! Largest number of active layers across the block
  integer :: ks_k, ke_k, kt, kb ! Per-column interface and layer bounds
  integer :: ks_s, ke_s     ! Per-column interfaces with nonzero shear source
  integer :: k_exit         ! TKE solver exit index
  integer :: k_e1_done, k_e1_need ! Lowest interface with valid e1 and required index
  integer :: k_td_lo, k_td_hi ! Dirty interface bounds for TKE_decay
  integer :: k_ks_lo, k_ks_hi ! Dirty interface bounds for K_src
  integer :: stage, itt_rino ! Sub-step stage and TKE-kappa iteration index
  logical :: col_active, searching_col, KQ_stale, need_KQ_out, single_col, need_ILd2
  logical :: iterating, going
  integer :: jj, II, k, K2, k_lo, k_hi, nzc, itt, itt_dt

  !$omp target enter data map(alloc: Idz, u_test, v_test, T_test, S_test, N2, S2, h_Int, dz_Int, &
  !$omp &                            dz_h_Int, kappa_mid, kappa_pred, tke_pred, I_L2_bdry, &
  !$omp &                            K_Q, K_Q_tmp, local_src_avg, tol_min, tol_max, tol_chg, dist_from_top, &
  !$omp &                            h_from_top, local_src, dK, dQ, cQ, cK, c1, I_Ld2, TKE_decay, k_src, &
  !$omp &                            dQmdK, dKdQ, e1)

  Ri_crit = CS%Rino_crit
  k0dt = dt*CS%kappa_0
  I_lz_rescale_sqr = 1.0 ; if (CS%lz_rescale > 0) I_lz_rescale_sqr = 1.0/(CS%lz_rescale*CS%lz_rescale)

  tol_dksrc = CS%kappa_src_max_chg
  if (tol_dksrc == 10.0) then
    tol_dksrc_low = 0.95
  else
    tol_dksrc_low = (tol_dksrc - 0.5)/tol_dksrc
  endif
  tol2 = 2.0*CS%kappa_tol_err
  dt_refinements = 5
  nz_max = nzc_max
  single_col = ((ni_s == 1) .and. (nj_s == 1))

  c_N2 = CS%C_N**2 ; c_S2 = CS%C_S**2
  q0 = CS%TKE_bg ; kappa0 = CS%kappa_0
  TKE_min = max(CS%TKE_bg, 1.0E-20*US%m_to_Z**2*US%T_to_s**2)
  Ilambda2 = 1.0 / CS%lambda**2
  kappa_trunc = CS%kappa_trunc
  tol_err = CS%kappa_tol_err
  kappa_tol_err = CS%kappa_tol_err
  vel_uf = CS%vel_underflow
  shearmix_2 = 2.0 * CS%Shearmix_rate
  fri_curv = CS%FRi_curvature
  L_to_Z = US%L_to_Z
  m_to_Z = US%m_to_Z
  H_to_Z = GV%H_to_Z
  is_Bouss = GV%Boussinesq
  dKdQ_bug = CS%dKdQ_iteration_bug
  restr_tol = CS%restrictive_tolerance_check
  max_KS_it = CS%max_KS_it
  max_RiNo_it = CS%max_RiNo_it
  ke_grid = GV%ke
  do_N2_init = (CS%id_N2_init > 0) .or. CS%debug
  do_S2_init = (CS%id_S2_init > 0) .or. CS%debug
  do_N2_mean = (CS%id_N2_mean > 0)
  do_S2_mean = (CS%id_S2_mean > 0)

  ! Advance every active column of the block in a single offloaded loop (setup + iterations)
  ! backed by block-sized device arrays, keeping inner vertical sweeps aligned to uniform
  ! starting indices so adjacent GPU threads coalesce accesses without host reductions or barriers.
  do concurrent (jj=1:nj_s, II=1:ni_s, do_col(II,jj)) &
               DO_LOCALITY(local(K, K2, k_lo, k_hi, kb, kt, nzc, itt, stage, itt_dt)) &
               DO_LOCALITY(local(halve_step, ref_step, max_halvings)) &
               DO_LOCALITY(local(ks_k, ke_k, ks_s, ke_s, itt_rino, ks_kappa, ke_kappa)) &
               DO_LOCALITY(local(ks_kappa_prev, ke_kappa_prev, ke_tke, k_exit)) &
               DO_LOCALITY(local(k_e1_done, k_e1_need, k_td_lo, k_td_hi, k_ks_lo, k_ks_hi)) &
               DO_LOCALITY(local(col_active, searching_col, valid_dt, do_Newton, abort_Newton)) &
               DO_LOCALITY(local(within_tolerance, iterating, going, KQ_stale, need_KQ_out, need_ILd2)) &
               DO_LOCALITY(local(dist_from_bot, h_from_bot, Norm, wt_a, wt_b, dt_rem, dt_test, dt_inc)) &
               DO_LOCALITY(local(dt_half, dt_now, dt_wt)) &
               DO_LOCALITY(local(Idtt, K_src_test, diffusive_src, chg_by_k0, f2_c)) &
               DO_LOCALITY(local(a_a, a_b, b1, b1nz_0, bd1, d1, kap_k, kap_in)) &
               DO_LOCALITY(local(h_k, N2_k, S2_k, dzh_k, td_k, Idz_km1, Idz_k, Nf_k, I_Ld2_k)) &
               DO_LOCALITY(local(kap_km1, kap_kp1, tke_km1, tke_k, tke_kp1)) &
               DO_LOCALITY(local(dkdq_km1, dkdq_k, cK_kp1, dK_k, dQ_k, dK_kp1, dQ_kp1)) &
               DO_LOCALITY(local(u_n, v_n, T_n, S_n, u_k, v_k, T_k, S_k, u_kb, v_kb, T_kb, S_kb)) &
               DO_LOCALITY(local(eden1, eden2, I_eden, ome, tke_src, bQd1, bQ, I_Q, kap_src)) &
               DO_LOCALITY(local(decay_term_k, bK, bKd1, v1, v2, decay_term_Q, Newton_test, kappa_mean)) &
               DO_LOCALITY(local(Newton_err, cQcomp, cKcomp, aQ_k, aQ_km1, dQdz_k, dQdz_km1)) &
               DO_LOCALITY(local(I_L2_k, K_src_k, dQmdK_k, cQ_k, cK_k, dz_k, K_Q_k, dQmdK_kp1, cQ_kp1)) &
               DO_LOCALITY(local(dQ_old, dK_old, tke_old, kap_old, u_old, v_old, T_old, S_old, dbdT_k, dbdS_k))
    nzc = nzc_2d(II,jj)
    f2_c = f2(II,jj)
    dt_rem = dt

    Idz(II,jj,1) = 1.0 / dz_lay(II,jj,1)
    dist_from_top(II,jj,1) = 0.0 ; h_from_top(II,jj,1) = 0.0
    h_Int(II,jj,1) = 0.0 ; h_Int(II,jj,2) = hlay(II,jj,1)
    dz_Int(II,jj,1) = 0.0 ; dz_Int(II,jj,2) = dz_lay(II,jj,1)
    if (abs(u(II,jj,1)) < vel_uf) u(II,jj,1) = 0.0
    if (abs(v(II,jj,1)) < vel_uf) v(II,jj,1) = 0.0
    do K=2,nzc
      Idz(II,jj,K) = 1.0 / dz_lay(II,jj,K)
      dist_from_top(II,jj,K) = dist_from_top(II,jj,K-1) + dz_lay(II,jj,K-1)
      h_from_top(II,jj,K) = h_from_top(II,jj,K-1) + hlay(II,jj,K-1)
      if (K <= nzc-1) then
        Norm = 1.0 / (hlay(II,jj,K)*(hlay(II,jj,K-1)+hlay(II,jj,K+1)) + 2.0*hlay(II,jj,K-1)*hlay(II,jj,K+1))
        wt_a = ((hlay(II,jj,K)+hlay(II,jj,K+1)) * hlay(II,jj,K-1)) * Norm
        wt_b = ((hlay(II,jj,K-1)+hlay(II,jj,K)) * hlay(II,jj,K+1)) * Norm
        h_Int(II,jj,K) = h_Int(II,jj,K) + hlay(II,jj,K) * wt_a
        h_Int(II,jj,K+1) = hlay(II,jj,K) * wt_b
        dz_Int(II,jj,K) = dz_Int(II,jj,K) + dz_lay(II,jj,K) * wt_a
        dz_Int(II,jj,K+1) = dz_lay(II,jj,K) * wt_b
      endif
      if (abs(u(II,jj,k)) < vel_uf) u(II,jj,k) = 0.0
      if (abs(v(II,jj,k)) < vel_uf) v(II,jj,k) = 0.0
      S2(II,jj,K) = (((u(II,jj,k)-u(II,jj,k-1))**2) + ((v(II,jj,k)-v(II,jj,k-1))**2)) * &
                    (L_to_Z*I_dz_int(II,jj,K))**2
      N2(II,jj,K) = max(0.0, I_dz_int(II,jj,K) * &
        (dbuoy_dT(II,jj,K) * (T(II,jj,k-1)-T(II,jj,k)) + dbuoy_dS(II,jj,K) * (Sal(II,jj,k-1)-Sal(II,jj,k))))
    enddo
    h_Int(II,jj,nzc) = h_Int(II,jj,nzc) + hlay(II,jj,nzc) ; h_Int(II,jj,nzc+1) = 0.0
    dz_Int(II,jj,nzc) = dz_Int(II,jj,nzc) + dz_lay(II,jj,nzc) ; dz_Int(II,jj,nzc+1) = 0.0
    S2(II,jj,1) = 0.0 ; S2(II,jj,nzc+1) = 0.0
    N2(II,jj,1) = 0.0 ; N2(II,jj,nzc+1) = 0.0
    TKE_decay(II,jj,1) = 0.0 ; TKE_decay(II,jj,nzc+1) = 0.0

    dist_from_bot = 0.0 ; h_from_bot = 0.0
    do K=nz_max,2,-1
      if (K > nzc) cycle
      dist_from_bot = dist_from_bot + dz_lay(II,jj,K)
      h_from_bot = h_from_bot + hlay(II,jj,K)
      I_L2_bdry(II,jj,K) = ((dist_from_top(II,jj,K) + dist_from_bot) * &
                            (h_from_top(II,jj,K) + h_from_bot)) / &
                           ((dist_from_top(II,jj,K) * dist_from_bot) * &
                            (h_from_top(II,jj,K) * h_from_bot))
      I_L2_bdry(II,jj,K) = I_lz_rescale_sqr*I_L2_bdry(II,jj,K)
    enddo

    do K=1,nzc+1
      if (is_Bouss) then
        dz_h_Int(II,jj,K) = H_to_Z
      elseif (K == 1) then
        dz_h_Int(II,jj,1) = 0.0
        if (hlay(II,jj,1) > 0.0) dz_h_Int(II,jj,1) = dz_lay(II,jj,1) / hlay(II,jj,1)
      elseif (h_Int(II,jj,K) > 0.0) then
        dz_h_Int(II,jj,K) = dz_Int(II,jj,K) / h_Int(II,jj,K)
      else
        dz_h_Int(II,jj,K) = dz_h_Int(II,jj,K-1)
      endif
      if (do_N2_init) N2_init(II,jj,K) = N2(II,jj,K)
      if (do_S2_init) S2_init(II,jj,K) = S2(II,jj,K)
      K_Q(II,jj,K) = 0.0
      kappa_avg(II,jj,K) = 0.0 ; tke_avg(II,jj,K) = 0.0
      if (do_N2_mean) N2_mean(II,jj,K) = 0.0
      if (do_S2_mean) S2_mean(II,jj,K) = 0.0
      local_src_avg(II,jj,K) = 0.0
      if (h_Int(II,jj,K) > 0.0) &
        local_src_avg(II,jj,K) = 0.1 * k0dt * I_dz_int(II,jj,K) / h_Int(II,jj,K)
    enddo

    col_active = .true.
    k_td_lo = 2 ; k_td_hi = nzc
    k_ks_lo = 2 ; k_ks_hi = nzc
    k_e1_done = nzc + 2

    do itt=1,max_KS_it
      if (.not.col_active) exit

      ! ----------------------------------------------------
      ! Calculate new values of u, v, rho, N^2 and S.
      ! ----------------------------------------------------

      do stage=1,3
        ! Recompute shear source only where N2/S2 changed since the previous stage.
        if (k_ks_lo <= k_ks_hi) then
          k_lo = merge(k_ks_lo, 2, single_col)
          do K=k_lo,k_ks_hi
            if (K < k_ks_lo) cycle
            N2_k = N2(II,jj,K) ; S2_k = S2(II,jj,K)
            if (N2_k < Ri_crit * S2_k) then
              K_src(II,jj,K) = (shearmix_2 * sqrt(S2_k)) * &
                               ((Ri_crit*S2_k - N2_k) / (Ri_crit*S2_k + fri_curv*N2_k))
            else
              k_src(II,jj,K) = 0.0
            endif
          enddo
          k_ks_lo = nzc+1 ; k_ks_hi = 0
        endif
        ks_s = nzc+1 ; ke_s = 0
        do K=2,nzc
          if (k_src(II,jj,K) > 0.0) then
            ke_s = K
            if (ks_s > K) ks_s = K
          endif
        enddo

        if (ks_s > ke_s) then
          do K=1,nzc+1
            kappa_pred(II,jj,K) = 0.0 ; tke_pred(II,jj,K) = TKE_min
            if (stage /= 2) K_Q(II,jj,K) = 0.0
          enddo
        else
          if (k_td_lo <= k_td_hi) then
            if (k_td_hi >= k_e1_done) k_e1_done = nzc + 2
            k_lo = merge(k_td_lo, 2, single_col)
            do K=k_lo,k_td_hi
              if (K < k_td_lo) cycle
              TKE_decay(II,jj,K) = sqrt(c_n2*N2(II,jj,K) + c_s2*S2(II,jj,K))
            enddo
            k_td_lo = nzc+1 ; k_td_hi = 0
          endif
          if ((itt == 1) .and. (stage == 1)) then
            do K=1,nzc+1
              kap_in = kappa(II,jj,K)
              kappa_pred(II,jj,K) = kap_in
              dK(II,jj,K) = -kap_in
              tke_pred(II,jj,K) = TKE_min
            enddo
          elseif (stage > 1) then
            do K=1,ks_k-1
              if (stage == 2) K_Q_tmp(II,jj,K) = 0.0
              kappa_pred(II,jj,K) = 0.0 ; dK(II,jj,K) = 0.0 ; tke_pred(II,jj,K) = TKE_min
            enddo
            k_lo = merge(ks_k, 2, single_col)
            do K=k_lo,ke_k
              if (K < ks_k) cycle
              if (stage == 2) K_Q_tmp(II,jj,K) = K_Q(II,jj,K)
              kap_in = kappa(II,jj,K)
              kappa_pred(II,jj,K) = kap_in
              dK(II,jj,K) = -kap_in
              if ((kap_in > 0.0) .and. (K_Q(II,jj,K) > 0.0)) then
                tke_pred(II,jj,K) = kap_in / K_Q(II,jj,K)
              else
                tke_pred(II,jj,K) = TKE_min
              endif
            enddo
            do K=ke_k+1,nzc+1
              if (stage == 2) K_Q_tmp(II,jj,K) = 0.0
              kappa_pred(II,jj,K) = 0.0 ; dK(II,jj,K) = 0.0 ; tke_pred(II,jj,K) = TKE_min
            enddo
          else
            do K=1,nzc+1
              kap_in = kappa(II,jj,K)
              kappa_pred(II,jj,K) = kap_in
              dK(II,jj,K) = -kap_in
              if ((kap_in > 0.0) .and. (K_Q(II,jj,K) > 0.0)) then
                tke_pred(II,jj,K) = kap_in / K_Q(II,jj,K)
              else
                tke_pred(II,jj,K) = TKE_min
              endif
            enddo
          endif

          ! Apply boundary conditions to kappa.
          kappa_pred(II,jj,1) = 0.0 ; kappa_pred(II,jj,nzc+1) = 0.0

          iterating = .true.
          do_Newton = .false. ; abort_Newton = .false.
          Newton_err = 0.2
          ks_kappa = 2 ; ke_kappa = nzc ; ks_kappa_prev = 2 ; ke_kappa_prev = nzc
          ke_tke = 0 ; k_exit = 0 ; KQ_stale = .false.
          ! Iterate here to convergence to within some tolerance of order tol_err.
          do itt_rino=1,max_RiNo_it
            if (.not.iterating) exit
            if (.not.do_Newton) ke_tke = max(ke_kappa,ke_kappa_prev)+1

            !   Once the solutions are close enough, use a Newton's method solver of the
            !  whole system to accelerate convergence.
            going = (iterating .and. do_Newton)
            if (going) then
              ks_kappa_prev = ks_kappa ; ke_kappa_prev = ke_kappa
              ke_kappa = nzc ; ks_kappa = 2
              dK(II,jj,1) = 0.0 ; cK(II,jj,2) = 0.0 ; cKcomp = 1.0 ; dKdQ(II,jj,1) = 0.0
              kap_km1 = kappa_pred(II,jj,1) ; kap_k = kappa_pred(II,jj,2)
              tke_km1 = tke_pred(II,jj,1) ; tke_k = tke_pred(II,jj,2)
              Idz_km1 = Idz(II,jj,1)
              aQ_k = (0.5*(kap_km1+kap_k)+kappa0) * Idz_km1
              dQdz_k = 0.5*(tke_km1 - tke_k)*Idz_km1
              if (tke_noflux_top_BC) then
                h_k = h_Int(II,jj,1) ; td_k = TKE_decay(II,jj,1)
                tke_src = h_k * (kappa0*dz_h_Int(II,jj,1)*S2(II,jj,1) - (tke_km1 - q0)*td_k) - &
                          aQ_k * (tke_km1 - tke_k)
                bQ = 1.0 / (aQ_k + h_k*td_k)
                cQ(II,jj,2) = aQ_k * bQ
                cQcomp = (h_k*td_k) * bQ
                dQmdK(II,jj,2) = -dQdz_k * bQ
                dQ(II,jj,1) = bQ * tke_src
              else
                dQ(II,jj,1) = 0.0 ; cQ(II,jj,2) = 0.0 ; cQcomp = 1.0 ; dQmdK(II,jj,2) = 0.0
              endif
              dkdq_km1 = 0.0 ; dK_kp1 = 0.0 ; dQ_kp1 = dQ(II,jj,1)
              do K=2,nzc
                kap_kp1 = kappa_pred(II,jj,K+1)
                tke_kp1 = tke_pred(II,jj,K+1)
                Idz_k = Idz(II,jj,k)
                h_k = h_Int(II,jj,K)
                dzh_k = dz_h_Int(II,jj,K)
                N2_k = N2(II,jj,K) ; S2_k = S2(II,jj,K)
                I_L2_k = I_L2_bdry(II,jj,K) ; K_src_k = K_src(II,jj,K) ; dQmdK_k = dQmdK(II,jj,K) ; cQ_k = cQ(II,jj,K)
                cK_k = cK(II,jj,K) ; dz_k = dz_Int(II,jj,K) ; td_k = TKE_decay(II,jj,k)
                I_Q = 1.0 / tke_k
                Nf_k = N2_k*Ilambda2 + f2_c
                I_Ld2_k = Nf_k * dzh_k*I_Q + I_L2_k
                I_Ld2(II,jj,K) = I_Ld2_k

                kap_src = h_k * (K_src_k - I_Ld2_k*kap_k) + &
                          Idz_km1*(kap_km1-kap_k) - Idz_k*(kap_k-kap_kp1)

                ! Ensure that the pivot is always positive, and that 0 <= cK <= 1.
                ! Otherwise do not use Newton's method.
                decay_term_k = -Idz_km1*dQmdK_k*dkdq_km1 + h_k*I_Ld2_k
                if (decay_term_k < 0.0) then
                  abort_Newton = .true. ; exit
                endif
                bK = 1.0 / (Idz_k + Idz_km1*cKcomp + decay_term_k)

                cK_kp1 = bK * Idz_k
                cK(II,jj,K+1) = cK_kp1
                cKcomp = bK * (Idz_km1*cKcomp + decay_term_k)
                if (dKdQ_bug) then
                  dkdq_k = bK * (Idz_km1*dkdq_km1*cQ_k + m_to_Z*Nf_k * I_Q**2 * kap_k)
                else
                  dkdq_k = bK * (Idz_km1*dkdq_km1*cQ_k + dz_k*Nf_k * I_Q**2 * kap_k)
                endif
                dKdQ(II,jj,K) = dkdq_k
                dK_k = bK * (kap_src + Idz_km1*dK_kp1 + Idz_km1*dkdq_km1*dQ_kp1)

                ! Truncate away negligibly small values of kappa.
                if (dK_k <= cKcomp*(kappa_trunc - kap_k)) then
                  dK_k = -cKcomp*kap_k
                elseif (dK_k < cKcomp*(2.0*kappa_trunc - kap_k)) then
                  dK_k = 2.0 * dK_k - cKcomp*(2.0*kappa_trunc - kap_k)
                endif
                dK(II,jj,K) = dK_k

                ! Solve for dQ(K)...
                aQ_km1 = aQ_k ; dQdz_km1 = dQdz_k
                aQ_k = (0.5*(kap_k+kap_kp1)+kappa0) * Idz_k
                dQdz_k = 0.5*(tke_k - tke_kp1)*Idz_k
                tke_src = h_k * ((dzh_k * ((kap_k + kappa0)*S2_k - kap_k*N2_k)) - (tke_k - q0)*td_k) - &
                          (aQ_k * (tke_k - tke_kp1) - aQ_km1 * (tke_km1 - tke_k))
                v1 = aQ_km1 + dQdz_km1*dkdq_km1
                v2 = (v1*dQmdK_k + dQdz_km1*cK_k) + &
                     ((dQdz_km1 - dQdz_k) + dz_k*(S2_k - N2_k))

                ! Ensure that the pivot is always positive, and that 0 <= cQ <= 1.
                ! Otherwise do not use Newton's method.
                decay_term_Q = h_k*td_k - dQdz_km1*dkdq_km1*cQ_k - v2*dkdq_k
                if (decay_term_Q < 0.0) then
                  abort_Newton = .true. ; exit
                endif
                bQ = 1.0 / (aQ_k + (cQcomp*aQ_km1 + decay_term_Q))

                cQ(II,jj,K+1) = aQ_k * bQ
                cQcomp = (cQcomp*aQ_km1 + decay_term_Q) * bQ
                dQmdK(II,jj,K+1) = (v2 * cK_kp1 - dQdz_k) * bQ

                ! Ensure that TKE+dQ will not drop below 0.5*TKE.
                dQ_k = max(bQ * ((v1 * dQ_kp1 + dQdz_km1*dK_kp1) + (v2 * dK_k + tke_src)), cQcomp*(-0.5*tke_k))
                dQ(II,jj,K) = dQ_k

                ! Check whether the next layer will be affected by any nonzero kappas.
                if ((itt_rino > 1) .and. (K > ke_s) .and. (dK_k == 0.0) .and. ((kap_k + kap_kp1) == 0.0)) then
                  ke_kappa = k-1 ; exit
                endif
                kap_km1 = kap_k ; kap_k = kap_kp1
                tke_km1 = tke_k ; tke_k = tke_kp1
                Idz_km1 = Idz_k ; dkdq_km1 = dkdq_k ; dK_kp1 = dK_k ; dQ_kp1 = dQ_k
              enddo
            endif

            going = .false.
            if (iterating .and. do_Newton) then
              if ((ke_kappa == nzc) .and. (.not. abort_Newton)) then
                dK(II,jj,nzc+1) = 0.0 ; dKdQ(II,jj,nzc+1) = 0.0
                if (tke_noflux_bottom_BC) then
                  K = nzc+1
                  aQ_km1 = aQ_k ; dQdz_km1 = dQdz_k ; aQ_k = 0.0
                  tke_src = h_Int(II,jj,K) * (kappa0*dz_h_Int(II,jj,K)*S2(II,jj,K) - &
                                              (tke_pred(II,jj,K) - q0)*TKE_decay(II,jj,K)) + &
                            aQ_km1 * (tke_pred(II,jj,K-1) - tke_pred(II,jj,K))
                  v1 = aQ_km1 + dQdz_km1*dKdQ(II,jj,K-1)
                  decay_term_Q = max(0.0, h_Int(II,jj,K)*TKE_decay(II,jj,K) - &
                                          dQdz_km1*dKdQ(II,jj,K-1)*cQ(II,jj,K))
                  if (decay_term_Q < 0.0) then
                    abort_Newton = .true.
                  else
                    bQ = 1.0 / (aQ_k + (cQcomp*aQ_km1 + decay_term_Q))
                    ! Ensure that TKE+dQ will not drop below 0.5*TKE.
                    dQ(II,jj,K) = max(bQ * ((v1 * dQ(II,jj,K-1) + dQdz_km1*dK(II,jj,K-1)) + tke_src), &
                                      -0.5*tke_pred(II,jj,K))
                    tke_pred(II,jj,K) = max(tke_pred(II,jj,K) + dQ(II,jj,K), TKE_min)
                  endif
                else
                  dQ(II,jj,nzc+1) = 0.0
                endif
              elseif (.not. abort_Newton) then
                kb = ke_kappa
                k_e1_need = kb + 2
                if (k_e1_need < k_e1_done) then
                  if (k_e1_done > nzc + 1) then
                    eden2 = kappa0 * Idz(II,jj,nzc)
                    if (tke_noflux_bottom_BC) then
                      eden1 = h_Int(II,jj,nzc+1)*TKE_decay(II,jj,nzc+1)
                      I_eden = 1.0 / (eden2 + eden1)
                      e1(II,jj,nzc+1) = eden2 * I_eden ; ome = eden1 * I_eden
                    else
                      e1(II,jj,nzc+1) = 0.0 ; ome = 1.0
                    endif
                    k_e1_done = nzc + 1
                  endif
                  k_hi = merge(k_e1_done-1, nz_max, single_col)
                  do K=k_hi,k_e1_need,-1
                    if (K >= k_e1_done) cycle
                    eden1 = h_Int(II,jj,K)*TKE_decay(II,jj,K) + ome * eden2
                    eden2 = kappa0 * Idz(II,jj,k-1)
                    I_eden = 1.0 / (eden2 + eden1)
                    e1(II,jj,K) = eden2 * I_eden ; ome = eden1 * I_eden
                  enddo
                  k_e1_done = min(k_e1_done, k_e1_need)
                endif
                ! Alter the first-guess determination of dQ(K).
                dQ(II,jj,kb+1) = dQ(II,jj,kb+1) / (1.0 - cQ(II,jj,kb+2)*e1(II,jj,kb+2))
                tke_pred(II,jj,kb+1) = max(tke_pred(II,jj,kb+1) + dQ(II,jj,kb+1), TKE_min)
                going = .true.
              endif
            endif
            do K=ke_kappa+2,nzc+1
              if (.not.going) exit
              dK(II,jj,K) = 0.0
              ! Ensure that TKE+dQ will not drop below 0.5*TKE.
              dQ(II,jj,K) = max(e1(II,jj,K)*dQ(II,jj,K-1), -0.5*tke_pred(II,jj,K))
              tke_pred(II,jj,K) = max(tke_pred(II,jj,K) + dQ(II,jj,K), TKE_min)
              if (abs(dQ(II,jj,K)) < roundoff*tke_pred(II,jj,K)) going = .false.
            enddo

            going = (iterating .and. do_Newton .and. .not.abort_Newton)
            if (going) then
              dQ_kp1 = dQ(II,jj,ke_kappa+1) ; dK_kp1 = dK(II,jj,ke_kappa+1)
              do K=ke_kappa,2,-1
                tke_k = tke_pred(II,jj,K) ; kap_k = kappa_pred(II,jj,K)
                dQ_old = dQ(II,jj,K) ; cQ_kp1 = cQ(II,jj,K+1) ; dQmdK_kp1 = dQmdK(II,jj,K+1)
                dK_old = dK(II,jj,K) ; cK_kp1 = cK(II,jj,K+1) ; dkdq_k = dKdQ(II,jj,K)
                ! Ensure that TKE+dQ will not drop below 0.5*TKE.
                dQ_k = max(dQ_old + (cQ_kp1*dQ_kp1 + dQmdK_kp1 * dK_kp1), -0.5*tke_k)
                dQ(II,jj,K) = dQ_k
                tke_pred(II,jj,K) = max(tke_k + dQ_k, TKE_min)
                dK_k = dK_old + (cK_kp1*dK_kp1 + dkdq_k * dQ_k)
                ! Truncate away negligibly small values of kappa.
                if (dK_k <= kappa_trunc - kap_k) then
                  dK_k = -kap_k
                  kappa_pred(II,jj,K) = 0.0
                  if ((K < ks_s) .and. (K+1 > ks_kappa)) ks_kappa = K+1
                elseif (dK_k < 2.0*kappa_trunc - kap_k) then
                  dK_k = 2.0*dK_k - (2.0*kappa_trunc - kap_k)
                  kappa_pred(II,jj,K) = max(kap_k + dK_k, 0.0)
                  if (K<=ks_kappa) ks_kappa = 2
                else
                  kappa_pred(II,jj,K) = kap_k + dK_k
                  if (K<=ks_kappa) ks_kappa = 2
                endif
                dK(II,jj,K) = dK_k
                dQ_kp1 = dQ_k ; dK_kp1 = dK_k
              enddo
              dQ_k = max(dQ(II,jj,1) + cQ(II,jj,2)*dQ_kp1 + dQmdK(II,jj,2) * dK_kp1, &
                         TKE_min - tke_pred(II,jj,1))
              dQ(II,jj,1) = dQ_k
              tke_pred(II,jj,1) = max(tke_pred(II,jj,1) + dQ_k, TKE_min)
              dK(II,jj,1) = 0.0
            endif

            ! Calculate TKE in columns not using Newton's method.
            if (iterating .and. .not.do_Newton) then
              kap_k = kappa_pred(II,jj,2)
              ! aQ is the coupling between adjacent interfaces [Z T-1 ~> m s-1].
              aQ_k = (0.5*(kappa_pred(II,jj,1)+kap_k) + kappa0) * Idz(II,jj,1)
              dQ(II,jj,1) = -tke_pred(II,jj,1)
              if (tke_noflux_top_BC) then
                h_k = h_Int(II,jj,1) ; td_k = TKE_decay(II,jj,1)
                tke_src = dz_h_Int(II,jj,1)*kappa0*S2(II,jj,1) + q0 * td_k
                bQd1 = h_k * td_k
                bQ = 1.0 / (bQd1 + aQ_k)
                tke_km1 = bQ * (h_k*tke_src)
                tke_pred(II,jj,1) = tke_km1
                cQ(II,jj,2) = aQ_k * bQ ; cQcomp = bQd1 * bQ
              else
                tke_km1 = q0
                tke_pred(II,jj,1) = q0 ; cQ(II,jj,2) = 0.0 ; cQcomp = 1.0
              endif
              do K=2,ke_tke-1
                tke_k = tke_pred(II,jj,K)
                kap_kp1 = kappa_pred(II,jj,K+1)
                Idz_k = Idz(II,jj,k) ; S2_k = S2(II,jj,K) ; N2_k = N2(II,jj,K) ; K_Q_k = K_Q(II,jj,K)
                h_k = h_Int(II,jj,K) ; dzh_k = dz_h_Int(II,jj,K) ; td_k = TKE_decay(II,jj,K)
                if (KQ_stale) then
                  K_Q_k = kap_k / max(tke_k, TKE_min) ; K_Q(II,jj,K) = K_Q_k
                endif
                aQ_km1 = aQ_k
                aQ_k = (0.5*(kap_k+kap_kp1) + kappa0) * Idz_k
                dQ(II,jj,K) = -tke_k
                tke_src = dzh_k*(kap_k + kappa0)*S2_k + q0*td_k
                bQd1 = h_k*(td_k + dzh_k*N2_k*K_Q_k) + cQcomp*aQ_km1
                bQ = 1.0 / (bQd1 + aQ_k)
                tke_km1 = bQ * (h_k*tke_src + aQ_km1*tke_km1)
                tke_pred(II,jj,K) = tke_km1
                cQ(II,jj,K+1) = aQ_k * bQ ; cQcomp = bQd1 * bQ
                kap_k = kap_kp1
              enddo
              KQ_stale = .false.
            endif

            k_exit = 0
            if (iterating .and. .not.do_Newton) then
              if ((ke_tke == nzc+1) .and. .not.(tke_noflux_bottom_BC)) then
                tke_pred(II,jj,nzc+1) = TKE_min
                dQ(II,jj,nzc+1) = 0.0
              else
                k = ke_tke ; aQ_km1 = aQ_k
                tke_src = dz_h_Int(II,jj,K)*kappa0*S2(II,jj,K) + q0*TKE_decay(II,jj,K)
                if (K == nzc+1) then
                  dQ(II,jj,K) = -tke_pred(II,jj,K)
                  bQ = 1.0 / (h_Int(II,jj,K)*TKE_decay(II,jj,K) + cQcomp*aQ_km1)
                  tke_pred(II,jj,K) = max(TKE_min, bQ * (h_Int(II,jj,K)*tke_src + aQ_km1*tke_pred(II,jj,K-1)))
                  dQ(II,jj,K) = tke_pred(II,jj,K) + dQ(II,jj,K)
                else
                  k_e1_need = K + 1
                  if (k_e1_need < k_e1_done) then
                    if (k_e1_done > nzc + 1) then
                      eden2 = kappa0 * Idz(II,jj,nzc)
                      if (tke_noflux_bottom_BC) then
                        eden1 = h_Int(II,jj,nzc+1)*TKE_decay(II,jj,nzc+1)
                        I_eden = 1.0 / (eden2 + eden1)
                        e1(II,jj,nzc+1) = eden2 * I_eden ; ome = eden1 * I_eden
                      else
                        e1(II,jj,nzc+1) = 0.0 ; ome = 1.0
                      endif
                      k_e1_done = nzc + 1
                    endif
                    k_hi = merge(k_e1_done-1, nz_max, single_col)
                    do K2=k_hi,k_e1_need,-1
                      if (K2 >= k_e1_done) cycle
                      eden1 = h_Int(II,jj,K2)*TKE_decay(II,jj,K2) + ome * eden2
                      eden2 = kappa0 * Idz(II,jj,K2-1)
                      I_eden = 1.0 / (eden2 + eden1)
                      e1(II,jj,K2) = eden2 * I_eden ; ome = eden1 * I_eden
                    enddo
                    k_e1_done = min(k_e1_done, k_e1_need)
                  endif
                  aQ_k = (0.5*(kappa_pred(II,jj,K)+kappa_pred(II,jj,K+1)) + kappa0) * Idz(II,jj,k)
                  bQ = 1.0 / ((h_Int(II,jj,K)*TKE_decay(II,jj,K) + cQcomp*aQ_km1) + aQ_k)
                  cQ(II,jj,K+1) = aQ_k * bQ
                  ! Account for all changes deeper in the water column.
                  dQ(II,jj,K) = -tke_pred(II,jj,K)
                  tke_pred(II,jj,K) = max((bQ * (h_Int(II,jj,K)*tke_src + aQ_km1*tke_pred(II,jj,K-1)) + &
                                      cQ(II,jj,K+1)*(tke_pred(II,jj,K+1) - e1(II,jj,K+1)*tke_pred(II,jj,K))) / &
                                     (1.0 - cQ(II,jj,K+1)*e1(II,jj,K+1)), TKE_min)
                  dQ(II,jj,K) = tke_pred(II,jj,K) + dQ(II,jj,K)
                  k_exit = nzc+2
                endif
              endif
            endif
            if (k_exit > 0) then
              do K=ke_tke+1,nzc+1
                dQ(II,jj,K) = e1(II,jj,K)*dQ(II,jj,K-1)
                tke_pred(II,jj,K) = max(tke_pred(II,jj,K) + dQ(II,jj,K), TKE_min)
                if (abs(dQ(II,jj,K)) < roundoff*tke_pred(II,jj,K)) then
                  k_exit = K ; exit
                endif
              enddo
              do K2=k_exit+1,nzc
                if (dQ(II,jj,K2) == 0.0) exit
                dQ(II,jj,K2) = 0.0
              enddo
            endif
            if (iterating .and. .not.do_Newton) then
              need_ILd2 = (itt_rino == 1) .and. (stage == 1) .and. (itt < max_KS_it)
              tke_kp1 = tke_pred(II,jj,ke_tke)
              do K=ke_tke-1,1,-1
                tke_old = tke_pred(II,jj,K) ; cQ_kp1 = cQ(II,jj,K+1) ; dQ_old = dQ(II,jj,K)
                if (need_ILd2) then
                  dzh_k = dz_h_Int(II,jj,K) ; N2_k = N2(II,jj,K) ; I_L2_k = I_L2_bdry(II,jj,K)
                endif
                tke_k = max(tke_old + cQ_kp1*tke_kp1, TKE_min)
                tke_pred(II,jj,K) = tke_k
                dQ(II,jj,K) = tke_k + dQ_old
                if (need_ILd2 .and. (K > 1)) &
                  I_Ld2(II,jj,K) = dzh_k*(N2_k*Ilambda2 + f2_c) / tke_k + I_L2_k
                tke_kp1 = tke_k
              enddo
            endif

            ! ----------------------------------------------------
            ! Calculate kappa, here defined at interfaces.
            ! ----------------------------------------------------

            ! Calculate kappa at interfaces.
            if (iterating .and. .not.do_Newton) then
              ke_kappa_prev = ke_kappa ; ks_kappa_prev = ks_kappa
              dK(II,jj,1) = 0.0
              cK(II,jj,2) = 0.0 ; cKcomp = 1.0
              need_ILd2 = (itt_rino > 1) .or. (stage /= 1) .or. (itt == max_KS_it)
              Idz_km1 = Idz(II,jj,1)
              kap_km1 = kappa_pred(II,jj,1)
              do K=2,nzc
                kap_old = kappa_pred(II,jj,K) ; h_k = h_Int(II,jj,K) ; Idz_k = Idz(II,jj,k) ; K_src_k = K_src(II,jj,K)
                if (need_ILd2) then
                  dzh_k = dz_h_Int(II,jj,K) ; N2_k = N2(II,jj,K) ; I_L2_k = I_L2_bdry(II,jj,K)
                  tke_k = tke_pred(II,jj,K)
                  I_Ld2_k = dzh_k*(N2_k*Ilambda2 + f2_c) / tke_k + I_L2_k
                  I_Ld2(II,jj,K) = I_Ld2_k
                else
                  I_Ld2_k = I_Ld2(II,jj,K)
                endif
                dK(II,jj,K) = -kap_old
                bKd1 = h_k*I_Ld2_k + cKcomp*Idz_km1
                bK = 1.0 / (bKd1 + Idz_k)

                kap_k = bK * (Idz_km1*kap_km1 + h_k * K_src_k)
                cK(II,jj,K+1) = Idz_k * bK ; cKcomp = bKd1 * bK

                if (kap_k < cKcomp*kappa_trunc) then
                  kap_k = 0.0
                  kappa_pred(II,jj,K) = 0.0
                  if (K > ke_s) then
                    ke_kappa = k-1 ; K_Q(II,jj,K) = 0.0 ; exit
                  endif
                elseif (kap_k < 2.0*cKcomp*kappa_trunc) then
                  kap_k = 2.0 * (kap_k - cKcomp*kappa_trunc)
                  kappa_pred(II,jj,K) = kap_k
                else
                  kappa_pred(II,jj,K) = kap_k
                endif
                Idz_km1 = Idz_k ; kap_km1 = kap_k
              enddo
              kb = ke_kappa
              kap_kp1 = kappa_pred(II,jj,kb)
              if (kap_kp1 > 0.0) then
                K_Q(II,jj,kb) = kap_kp1 / tke_pred(II,jj,kb)
              else
                K_Q(II,jj,kb) = 0.0
              endif
              dK(II,jj,kb) = dK(II,jj,kb) + kap_kp1
              do K=ke_kappa+2,ke_kappa_prev
                if (itt_rino > 1) dK(II,jj,K) = -kappa_pred(II,jj,K)
                kappa_pred(II,jj,K) = 0.0 ; K_Q(II,jj,K) = 0.0
              enddo
              do K=ke_kappa-1,2,-1
                kap_old = kappa_pred(II,jj,K) ; cK_kp1 = cK(II,jj,K+1) ; dK_old = dK(II,jj,K)
                tke_k = tke_pred(II,jj,K)
                kap_k = kap_old + cK_kp1*kap_kp1
                ! Neglect values that are smaller than kappa_trunc.
                if (kap_k <= kappa_trunc) then
                  kap_k = 0.0
                  kappa_pred(II,jj,K) = 0.0
                  if (K < ks_s) then
                    ks_kappa = k+1 ; K_Q(II,jj,K) = 0.0 ; exit
                  endif
                elseif (kap_k < 2.0*kappa_trunc) then
                  kap_k = 2.0 * (kap_k - kappa_trunc)
                  kappa_pred(II,jj,K) = kap_k
                else
                  kappa_pred(II,jj,K) = kap_k
                endif

                dK(II,jj,K) = dK_old + kap_k
                if (kap_k > 0.0) then
                  K_Q(II,jj,K) = kap_k / tke_k
                else
                  K_Q(II,jj,K) = 0.0
                endif
                kap_kp1 = kap_k
              enddo
              do K=ks_kappa_prev,ks_kappa-2
                kappa_pred(II,jj,K) = 0.0 ; K_Q(II,jj,K) = 0.0
              enddo
            endif

            ! Test kappa for convergence...
            if (iterating) then
              if ((tol_err < Newton_err) .and. (.not.abort_Newton)) then
                !  A lower tolerance is used to switch to Newton's method than to switch back.
                Newton_test = Newton_err ; if (do_Newton) Newton_test = 2.0*Newton_err
                within_tolerance = .true. ; do_Newton = .true.
                do K=min(ks_kappa,ks_kappa_prev),max(ke_kappa,ke_kappa_prev)
                  kappa_mean = kappa0 + (kappa_pred(II,jj,K) - 0.5*dK(II,jj,K))
                  if (abs(dK(II,jj,K)) > Newton_test * kappa_mean) then
                    if (do_Newton) abort_Newton = .true.
                    within_tolerance = .false. ; do_Newton = .false. ; exit
                  elseif (abs(dK(II,jj,K)) > tol_err * kappa_mean) then
                    within_tolerance = .false. ; if (.not.do_Newton) exit
                  endif
                  if (abs(dQ(II,jj,K)) > Newton_test*(tke_pred(II,jj,K) - 0.5*dQ(II,jj,K))) then
                    if (do_Newton) abort_Newton = .true.
                    do_Newton = .false. ; if (.not.within_tolerance) exit
                  endif
                enddo
              else
                within_tolerance = .true.
                do K=min(ks_kappa,ks_kappa_prev),max(ke_kappa,ke_kappa_prev)
                  if (abs(dK(II,jj,K)) > tol_err * (kappa0 + (kappa_pred(II,jj,K) - 0.5*dK(II,jj,K)))) then
                    within_tolerance = .false. ; exit
                  endif
                enddo
              endif
            endif

            if (iterating .and. abort_Newton) then
              do_Newton = .false. ; abort_Newton = .false.
              ! We went to Newton too quickly last time, so restrict the tolerance.
              Newton_err = 0.5*Newton_err
              ke_kappa_prev = nzc
              KQ_stale = .true.
            endif

            if (iterating .and. within_tolerance) iterating = .false.
          enddo ! end itt_rino

          need_KQ_out = (stage == 1) .or. ((stage == 3) .and. (dt_rem > dt_now))
          if (need_KQ_out .and. KQ_stale) then
            do K=2,nzc
              if (kappa_pred(II,jj,K) > 0.0) then
                K_Q(II,jj,K) = kappa_pred(II,jj,K) / max(tke_pred(II,jj,K), TKE_min)
              else
                K_Q(II,jj,K) = 0.0
              endif
            enddo
          endif
          if (need_KQ_out .and. do_Newton) then
            do K=1,ks_kappa-1 ; K_Q(II,jj,K) = 0.0 ; enddo
            k_lo = merge(ks_kappa, 2, single_col)
            do K=k_lo,ke_kappa
              if (K < ks_kappa) cycle
              if (kappa_pred(II,jj,K) > 0.0) then
                K_Q(II,jj,K) = kappa_pred(II,jj,K) / tke_pred(II,jj,K)
              else
                K_Q(II,jj,K) = 0.0
              endif
            enddo
            do K=ke_kappa+1,nzc+1 ; K_Q(II,jj,K) = 0.0 ; enddo
          endif
        endif ! end find_kappa_tke

        ! Stage-specific time-step selection / midpoint / averages
        if (stage == 1) then
          ks_k = ke_grid+1 ; ke_k = 0
          do K=1,nzc+1
            tke(II,jj,K) = tke_pred(II,jj,K)
            kap_k = kappa_pred(II,jj,K)
            kappa(II,jj,K) = kap_k
            if ((K >= 2) .and. (K <= nzc)) then
              if (kap_k > 0.0) then
                if (K < ks_k) ks_k = K
                ke_k = K
              endif
            endif
          enddo
          if (ke_k == nzc) kappa(II,jj,nzc+1) = 0.0

          if (ke_k < ks_k) then
            dt_wt = dt_rem / dt ; dt_rem = 0.0
            do K=1,nzc+1
              tke_avg(II,jj,K) = tke_avg(II,jj,K) + dt_wt*tke(II,jj,K)
            enddo
            col_active = .false. ; exit
          endif

          kt = max(ks_k-1, 1) ; kb = min(ke_k, nzc)
          ! Determine how long to use this value of kappa (dt_now).
          if (itt == max_KS_it) then
            dt_now = dt_rem
          else
            ! Limit dt_now so that |k_src(k)-kappa_src(k)| < tol * local_src(k)
            k_lo = merge(max(ks_k-1, 2), 2, single_col)
            do K=k_lo,min(ke_k+1,nzc)
              if (K < ks_k-1) cycle
              h_k = h_Int(II,jj,K)
              Idz_km1 = Idz(II,jj,k-1) ; Idz_k = Idz(II,jj,k)
              kap_k = kappa(II,jj,K)
              diffusive_src = Idz_km1*(kappa(II,jj,K-1)-kap_k) + Idz_k*(kappa(II,jj,K+1)-kap_k)
              chg_by_k0 = kappa0 * ((Idz_km1+Idz_k) / h_k + I_Ld2(II,jj,K))
              if (diffusive_src <= 0.0) then
                local_src(II,jj,K) = k_src(II,jj,K) + chg_by_k0
              else
                local_src(II,jj,K) = (k_src(II,jj,K) + chg_by_k0) + diffusive_src / h_k
              endif
              tol_max(II,jj,K) = k_src(II,jj,K) + tol_dksrc * local_src(II,jj,K)
              tol_min(II,jj,K) = k_src(II,jj,K) - tol_dksrc_low * local_src(II,jj,K)
              tol_chg(II,jj,K) = tol2 * local_src_avg(II,jj,K)
            enddo

            max_halvings = (max_KS_it+1-itt)/2
            dt_test = dt_rem ; dt_inc = 0.0
            searching_col = (max_halvings > 0)
            halve_step = 1 ; ref_step = 0
            do itt_dt=1,max_halvings+dt_refinements
              if ((.not.searching_col) .and. (ref_step == 0)) exit
              if (searching_col) then
                dt_half = 0.5*dt_test ; Idtt = 1.0 / dt_test
              else
                dt_half = 0.5*(dt_test + dt_inc) ; Idtt = 1.0 / (dt_test + dt_inc)
              endif

              if (dt_half > 0.0) then
                a_b = dt_half*(kappa(II,jj,kt+1)*I_dz_int(II,jj,kt+1))
                h_k = hlay(II,jj,kt)
                b1 = 1.0 / (h_k + a_b)
                c1(II,jj,kt+1) = a_b * b1 ; d1 = h_k * b1
                u_n = (b1 * h_k)*u(II,jj,kt) ; v_n = (b1 * h_k)*v(II,jj,kt)
                T_n = (b1 * h_k)*T(II,jj,kt) ; S_n = (b1 * h_k)*Sal(II,jj,kt)
                u_test(II,jj,kt) = u_n ; v_test(II,jj,kt) = v_n
                T_test(II,jj,kt) = T_n ; S_test(II,jj,kt) = S_n
                k_lo = merge(kt+1, 2, single_col)
                do K=k_lo,kb-1
                  if (K <= kt) cycle
                  a_a = a_b
                  a_b = dt_half*(kappa(II,jj,K+1)*I_dz_int(II,jj,K+1))
                  h_k = hlay(II,jj,k)
                  u_old = u(II,jj,k) ; v_old = v(II,jj,k) ; T_old = T(II,jj,k) ; S_old = Sal(II,jj,k)
                  bd1 = h_k + d1*a_a
                  b1 = 1.0 / (bd1 + a_b)
                  c1(II,jj,K+1) = a_b * b1 ; d1 = bd1 * b1
                  u_n = b1 * (h_k*u_old + a_a*u_n) ; u_test(II,jj,k) = u_n
                  v_n = b1 * (h_k*v_old + a_a*v_n) ; v_test(II,jj,k) = v_n
                  T_n = b1 * (h_k*T_old + a_a*T_n) ; T_test(II,jj,k) = T_n
                  S_n = b1 * (h_k*S_old + a_a*S_n) ; S_test(II,jj,k) = S_n
                enddo

                a_a = a_b
                h_k = hlay(II,jj,kb)
                b1 = 1.0 / (h_k + d1*a_a)
                T_kb = b1 * (h_k*T(II,jj,kb) + a_a*T_n)
                S_kb = b1 * (h_k*Sal(II,jj,kb) + a_a*S_n)
                if (kb == nzc) then
                  a_b = dt_half*(kappa(II,jj,nzc+1)*I_dz_int(II,jj,nzc+1))
                  b1nz_0 = 1.0 / ((h_k + d1*a_a) + a_b)
                else
                  b1nz_0 = b1
                endif
                u_kb = b1nz_0 * (h_k*u(II,jj,kb) + a_a*u_n)
                v_kb = b1nz_0 * (h_k*v(II,jj,kb) + a_a*v_n)
                if (abs(u_kb) < vel_uf) u_kb = 0.0
                if (abs(v_kb) < vel_uf) v_kb = 0.0

                u_n = u_kb ; v_n = v_kb ; T_n = T_kb ; S_n = S_kb
                k_hi = merge(kb-1, nz_max-1, single_col)
                do k=k_hi,kt,-1
                  if (k >= kb) cycle
                  cK_kp1 = c1(II,jj,k+1)
                  Idz_k = I_dz_int(II,jj,K+1) ; u_old = u_test(II,jj,k) ; v_old = v_test(II,jj,k)
                  T_old = T_test(II,jj,k) ; S_old = S_test(II,jj,k) ; dbdT_k = dbuoy_dT(II,jj,K+1)
                  dbdS_k = dbuoy_dS(II,jj,K+1)
                  u_k = u_old + cK_kp1*u_n
                  v_k = v_old + cK_kp1*v_n
                  if (abs(u_k) < vel_uf) u_k = 0.0
                  if (abs(v_k) < vel_uf) v_k = 0.0
                  T_k = T_old + cK_kp1*T_n
                  S_k = S_old + cK_kp1*S_n
                  S2(II,jj,K+1) = (((u_n-u_k)**2) + ((v_n-v_k)**2)) * (L_to_Z*Idz_k)**2
                  N2(II,jj,K+1) = max(0.0, Idz_k * &
                    (dbdT_k * (T_k-T_n) + dbdS_k * (S_k-S_n)))
                  u_n = u_k ; v_n = v_k ; T_n = T_k ; S_n = S_k
                enddo
              else
                do k=1,nzc
                  u_test(II,jj,k) = u(II,jj,k) ; v_test(II,jj,k) = v(II,jj,k)
                  T_test(II,jj,k) = T(II,jj,k) ; S_test(II,jj,k) = Sal(II,jj,k)
                  if (abs(u_test(II,jj,k)) < vel_uf) u_test(II,jj,k) = 0.0
                  if (abs(v_test(II,jj,k)) < vel_uf) v_test(II,jj,k) = 0.0
                enddo
                k_lo = merge(kt+1, 2, single_col)
                do K=k_lo,kb
                  if (K <= kt) cycle
                  Idz_k = I_dz_int(II,jj,K)
                  S2(II,jj,K) = (((u_test(II,jj,k)-u_test(II,jj,k-1))**2) + &
                                 ((v_test(II,jj,k)-v_test(II,jj,k-1))**2)) * (L_to_Z*Idz_k)**2
                  N2(II,jj,K) = max(0.0, Idz_k * &
                    (dbuoy_dT(II,jj,K) * (T_test(II,jj,k-1)-T_test(II,jj,k)) + &
                     dbuoy_dS(II,jj,K) * (S_test(II,jj,k-1)-S_test(II,jj,k))))
                enddo
                u_n = u_test(II,jj,kt) ; v_n = v_test(II,jj,kt)
                T_n = T_test(II,jj,kt) ; S_n = S_test(II,jj,kt)
                u_kb = u_test(II,jj,kb) ; v_kb = v_test(II,jj,kb)
                T_kb = T_test(II,jj,kb) ; S_kb = S_test(II,jj,kb)
              endif

              if (kt > 1) then
                Idz_k = I_dz_int(II,jj,kt)
                S2(II,jj,kt) = (((u_n-u(II,jj,kt-1))**2) + ((v_n-v(II,jj,kt-1))**2)) * (L_to_Z*Idz_k)**2
                N2(II,jj,kt) = max(0.0, Idz_k * &
                  (dbuoy_dT(II,jj,kt) * (T(II,jj,kt-1)-T_n) + dbuoy_dS(II,jj,kt) * (Sal(II,jj,kt-1)-S_n)))
              endif
              if (kb < nzc) then
                Idz_k = I_dz_int(II,jj,kb+1)
                S2(II,jj,kb+1) = (((u(II,jj,kb+1)-u_kb)**2) + ((v(II,jj,kb+1)-v_kb)**2)) * (L_to_Z*Idz_k)**2
                N2(II,jj,kb+1) = max(0.0, Idz_k * &
                  (dbuoy_dT(II,jj,kb+1) * (T_kb-T(II,jj,kb+1)) + dbuoy_dS(II,jj,kb+1) * (S_kb-Sal(II,jj,kb+1))))
              endif

              valid_dt = .true.
              k_lo = merge(max(ks_k-1, 2), 2, single_col)
              do K=k_lo,min(ke_k+1,nzc)
                if (K < ks_k-1) cycle
                N2_k = N2(II,jj,K) ; S2_k = S2(II,jj,K)
                if (N2_k < Ri_crit * S2_k) then
                  K_src_test = (shearmix_2 * sqrt(S2_k)) * &
                      ((Ri_crit*S2_k - N2_k) / (Ri_crit*S2_k + fri_curv*N2_k))
                  if (searching_col .and. restr_tol) then
                    if ((K_src_test > min(tol_max(II,jj,K), k_src(II,jj,K) + Idtt*tol_chg(II,jj,K))) .or. &
                        (K_src_test < max(tol_min(II,jj,K), k_src(II,jj,K) - Idtt*tol_chg(II,jj,K)))) then
                      valid_dt = .false. ; exit
                    endif
                  else
                    if ((K_src_test > max(tol_max(II,jj,K), k_src(II,jj,K) + Idtt*tol_chg(II,jj,K))) .or. &
                        (K_src_test < min(tol_min(II,jj,K), k_src(II,jj,K) - Idtt*tol_chg(II,jj,K)))) then
                      valid_dt = .false. ; exit
                    endif
                  endif
                else
                  if (0.0 < min(tol_min(II,jj,K), k_src(II,jj,K) - Idtt*tol_chg(II,jj,K))) then
                    valid_dt = .false. ; exit
                  endif
                endif
              enddo

              if (searching_col) then
                if (valid_dt) then
                  searching_col = .false.
                  if (dt_test < dt_rem) then
                    dt_inc = 0.5*dt_test ; ref_step = 1
                  else
                    exit
                  endif
                else
                  dt_test = 0.5*dt_test
                  if (halve_step >= max_halvings) exit
                  halve_step = halve_step + 1
                endif
              else
                if (valid_dt) dt_test = dt_test + dt_inc
                dt_inc = 0.5*dt_inc
                if (ref_step >= dt_refinements) exit
                ref_step = ref_step + 1
              endif
            enddo

            dt_now = min(dt_test*(1.0+kappa_tol_err)+dt_inc, dt_rem)
            if (dt_now < dt_rem) then
              do K=2,nzc
                if ((K < ks_k-1) .or. (K > ke_k+1)) then
                  chg_by_k0 = kappa0 * ((Idz(II,jj,k-1)+Idz(II,jj,k)) / h_Int(II,jj,K) + I_Ld2(II,jj,K))
                  local_src(II,jj,K) = k_src(II,jj,K) + chg_by_k0
                endif
                local_src_avg(II,jj,K) = local_src_avg(II,jj,K) + dt_now * local_src(II,jj,K)
              enddo
            endif
          endif

        elseif (stage == 2) then
          ks_k = ke_grid+1 ; ke_k = 0
          do K=1,nzc+1
            if (ks_s <= ke_s) K_Q(II,jj,K) = K_Q_tmp(II,jj,K)
            kap_k = 0.5*(kappa(II,jj,K) + kappa_pred(II,jj,K))
            kappa_mid(II,jj,K) = kap_k
            if (kap_k > 0.0) then
              if (K < ks_k) ks_k = K
              ke_k = K
            endif
          enddo
          kt = max(ks_k-1, 1) ; kb = min(ke_k, nzc)

        else ! stage == 3
          dt_wt = dt_now / dt ; dt_rem = dt_rem - dt_now
          do K=1,nzc+1
            kap_k = 0.5*(kappa(II,jj,K) + kappa_pred(II,jj,K))
            kappa_mid(II,jj,K) = kap_k
            kappa_avg(II,jj,K) = kappa_avg(II,jj,K) + kap_k*dt_wt
            tke_avg(II,jj,K) = tke_avg(II,jj,K) + dt_wt*0.5*(tke_pred(II,jj,K) + tke(II,jj,K))
            if (do_N2_mean) N2_mean(II,jj,K) = N2_mean(II,jj,K) + dt_wt*N2(II,jj,K)
            if (do_S2_mean) S2_mean(II,jj,K) = S2_mean(II,jj,K) + dt_wt*S2(II,jj,K)
            kappa(II,jj,K) = kappa_pred(II,jj,K)
          enddo
          if (dt_rem <= 0.0) then
            col_active = .false. ; exit
          endif
          kt = 1 ; kb = nzc
        endif

        ! Update the values of u, v, T, Sal, N2, and S2 for the next iteration.
        if (kt <= kb) then
          k_td_lo = min(k_td_lo, max(kt, 2))
          k_td_hi = max(k_td_hi, min(kb+1, nzc))
          k_ks_lo = min(k_ks_lo, max(kt, 2))
          k_ks_hi = max(k_ks_hi, min(kb+1, nzc))
          if (dt_now > 0.0) then
            if (stage == 1) then
              kap_k = kappa(II,jj,kt+1)
            else
              kap_k = kappa_mid(II,jj,kt+1)
            endif
            a_b = dt_now*(kap_k*I_dz_int(II,jj,kt+1))
            h_k = hlay(II,jj,kt)
            b1 = 1.0 / (h_k + a_b)
            c1(II,jj,kt+1) = a_b * b1 ; d1 = h_k * b1
            u_n = (b1 * h_k)*u(II,jj,kt) ; v_n = (b1 * h_k)*v(II,jj,kt)
            T_n = (b1 * h_k)*T(II,jj,kt) ; S_n = (b1 * h_k)*Sal(II,jj,kt)
            u_test(II,jj,kt) = u_n ; v_test(II,jj,kt) = v_n
            T_test(II,jj,kt) = T_n ; S_test(II,jj,kt) = S_n
            k_lo = merge(kt+1, 2, single_col)
            do K=k_lo,kb-1
              if (K <= kt) cycle
              a_a = a_b
              if (stage == 1) then
                kap_k = kappa(II,jj,K+1)
              else
                kap_k = kappa_mid(II,jj,K+1)
              endif
              a_b = dt_now*(kap_k*I_dz_int(II,jj,K+1))
              h_k = hlay(II,jj,k)
              u_old = u(II,jj,k) ; v_old = v(II,jj,k) ; T_old = T(II,jj,k) ; S_old = Sal(II,jj,k)
              bd1 = h_k + d1*a_a
              b1 = 1.0 / (bd1 + a_b)
              c1(II,jj,K+1) = a_b * b1 ; d1 = bd1 * b1
              u_n = b1 * (h_k*u_old + a_a*u_n) ; u_test(II,jj,k) = u_n
              v_n = b1 * (h_k*v_old + a_a*v_n) ; v_test(II,jj,k) = v_n
              T_n = b1 * (h_k*T_old + a_a*T_n) ; T_test(II,jj,k) = T_n
              S_n = b1 * (h_k*S_old + a_a*S_n) ; S_test(II,jj,k) = S_n
            enddo

            a_a = a_b
            h_k = hlay(II,jj,kb)
            b1 = 1.0 / (h_k + d1*a_a)
            T_kb = b1 * (h_k*T(II,jj,kb) + a_a*T_n)
            S_kb = b1 * (h_k*Sal(II,jj,kb) + a_a*S_n)
            if (kb == nzc) then
              if (stage == 1) then
                kap_k = kappa(II,jj,nzc+1)
              else
                kap_k = kappa_mid(II,jj,nzc+1)
              endif
              a_b = dt_now*(kap_k*I_dz_int(II,jj,nzc+1))
              b1nz_0 = 1.0 / ((h_k + d1*a_a) + a_b)
            else
              b1nz_0 = b1
            endif
            u_kb = b1nz_0 * (h_k*u(II,jj,kb) + a_a*u_n)
            v_kb = b1nz_0 * (h_k*v(II,jj,kb) + a_a*v_n)
            if (abs(u_kb) < vel_uf) u_kb = 0.0
            if (abs(v_kb) < vel_uf) v_kb = 0.0
            if (stage == 3) then
              u(II,jj,kb) = u_kb ; v(II,jj,kb) = v_kb
              T(II,jj,kb) = T_kb ; Sal(II,jj,kb) = S_kb
            endif

            u_n = u_kb ; v_n = v_kb ; T_n = T_kb ; S_n = S_kb
            k_hi = merge(kb-1, nz_max-1, single_col)
            do k=k_hi,kt,-1
              if (k >= kb) cycle
              cK_kp1 = c1(II,jj,k+1)
              Idz_k = I_dz_int(II,jj,K+1) ; u_old = u_test(II,jj,k) ; v_old = v_test(II,jj,k)
              T_old = T_test(II,jj,k) ; S_old = S_test(II,jj,k) ; dbdT_k = dbuoy_dT(II,jj,K+1)
              dbdS_k = dbuoy_dS(II,jj,K+1)
              u_k = u_old + cK_kp1*u_n
              v_k = v_old + cK_kp1*v_n
              if (abs(u_k) < vel_uf) u_k = 0.0
              if (abs(v_k) < vel_uf) v_k = 0.0
              T_k = T_old + cK_kp1*T_n
              S_k = S_old + cK_kp1*S_n
              S2(II,jj,K+1) = (((u_n-u_k)**2) + ((v_n-v_k)**2)) * (L_to_Z*Idz_k)**2
              N2(II,jj,K+1) = max(0.0, Idz_k * &
                (dbdT_k * (T_k-T_n) + dbdS_k * (S_k-S_n)))
              if (stage == 3) then
                u(II,jj,k) = u_k ; v(II,jj,k) = v_k
                T(II,jj,k) = T_k ; Sal(II,jj,k) = S_k
              endif
              u_n = u_k ; v_n = v_k ; T_n = T_k ; S_n = S_k
            enddo
          else
            do k=1,nzc
              u_test(II,jj,k) = u(II,jj,k) ; v_test(II,jj,k) = v(II,jj,k)
              T_test(II,jj,k) = T(II,jj,k) ; S_test(II,jj,k) = Sal(II,jj,k)
              if (abs(u_test(II,jj,k)) < vel_uf) u_test(II,jj,k) = 0.0
              if (abs(v_test(II,jj,k)) < vel_uf) v_test(II,jj,k) = 0.0
              if (stage == 3) then
                u(II,jj,k) = u_test(II,jj,k) ; v(II,jj,k) = v_test(II,jj,k)
              endif
            enddo
            k_lo = merge(kt+1, 2, single_col)
            do K=k_lo,kb
              if (K <= kt) cycle
              Idz_k = I_dz_int(II,jj,K)
              S2(II,jj,K) = (((u_test(II,jj,k)-u_test(II,jj,k-1))**2) + &
                             ((v_test(II,jj,k)-v_test(II,jj,k-1))**2)) * (L_to_Z*Idz_k)**2
              N2(II,jj,K) = max(0.0, Idz_k * &
                (dbuoy_dT(II,jj,K) * (T_test(II,jj,k-1)-T_test(II,jj,k)) + &
                 dbuoy_dS(II,jj,K) * (S_test(II,jj,k-1)-S_test(II,jj,k))))
            enddo
            u_n = u_test(II,jj,kt) ; v_n = v_test(II,jj,kt)
            T_n = T_test(II,jj,kt) ; S_n = S_test(II,jj,kt)
            u_kb = u_test(II,jj,kb) ; v_kb = v_test(II,jj,kb)
            T_kb = T_test(II,jj,kb) ; S_kb = S_test(II,jj,kb)
          endif

          S2(II,jj,1) = 0.0 ; S2(II,jj,nzc+1) = 0.0
          N2(II,jj,1) = 0.0 ; N2(II,jj,nzc+1) = 0.0
          if (kt > 1) then
            Idz_k = I_dz_int(II,jj,kt)
            S2(II,jj,kt) = (((u_n-u(II,jj,kt-1))**2) + ((v_n-v(II,jj,kt-1))**2)) * (L_to_Z*Idz_k)**2
            N2(II,jj,kt) = max(0.0, Idz_k * &
              (dbuoy_dT(II,jj,kt) * (T(II,jj,kt-1)-T_n) + dbuoy_dS(II,jj,kt) * (Sal(II,jj,kt-1)-S_n)))
          endif
          if (kb < nzc) then
            Idz_k = I_dz_int(II,jj,kb+1)
            S2(II,jj,kb+1) = (((u(II,jj,kb+1)-u_kb)**2) + ((v(II,jj,kb+1)-v_kb)**2)) * (L_to_Z*Idz_k)**2
            N2(II,jj,kb+1) = max(0.0, Idz_k * &
              (dbuoy_dT(II,jj,kb+1) * (T_kb-T(II,jj,kb+1)) + dbuoy_dS(II,jj,kb+1) * (S_kb-Sal(II,jj,kb+1))))
          endif
        endif
      enddo ! end stage loop
    enddo ! end itt loop
  enddo ! end column (II, jj) loop

  !$omp target exit data map(delete: Idz, u_test, v_test, T_test, S_test, N2, S2, h_Int, dz_Int, &
  !$omp &                            dz_h_Int, kappa_mid, kappa_pred, tke_pred, I_L2_bdry, &
  !$omp &                            K_Q, K_Q_tmp, local_src_avg, tol_min, tol_max, tol_chg, dist_from_top, &
  !$omp &                            h_from_top, local_src, dK, dQ, cQ, cK, c1, I_Ld2, TKE_decay, k_src, &
  !$omp &                            dQmdK, dKdQ, e1)

end subroutine kappa_shear_subblock

!> This subroutine initializes the parameters that regulate shear-driven mixing
function kappa_shear_init(Time, G, GV, US, param_file, diag, CS)
  type(time_type),         intent(in)    :: Time !< The current model time.
  type(ocean_grid_type),   intent(in)    :: G    !< The ocean's grid structure.
  type(verticalGrid_type), intent(in)    :: GV   !< The ocean's vertical grid structure.
  type(unit_scale_type),   intent(in)    :: US   !< A dimensional unit scaling type
  type(param_file_type),   intent(in)    :: param_file !< A structure to parse for run-time
                                                 !! parameters.
  type(diag_ctrl), target, intent(inout) :: diag !< A structure that is used to regulate diagnostic
                                                 !! output.
  type(Kappa_shear_CS),    pointer       :: CS   !< A pointer that is set to point to the control
                                                 !! structure for this module
  logical :: kappa_shear_init !< True if module is to be used, False otherwise

  ! Local variables
  real :: KD_normal ! The KD of the main model, read here only as a parameter
                    ! for setting the default of KD_SMOOTH [Z2 T-1 ~> m2 s-1]
  real :: kappa_0_default ! The default value for KD_KAPPA_SHEAR_0 [Z2 T-1 ~> m2 s-1]
  logical :: merge_mixedlayer
  integer :: number_of_OBC_segments
  logical :: debug_shear
  logical :: enable_bugs  ! If true, the defaults for recently added bug-fix flags are set to
                          ! recreate the bugs, or if false bugs are only used if actively selected.
  logical :: just_read ! If true, this module is not used, so only read the parameters.
#ifdef __NVCOMPILER_OPENMP_GPU
  !   On the device the whole domain is taken as a single block, so that every column is an
  ! independent task in one kernel launch.
  integer, parameter :: default_niblock = 0 !< Default i block size, 0 being the full domain [nondim].
  integer, parameter :: default_njblock = 0 !< Default j block size, 0 being the full domain [nondim].
#else
  !   A block that is 17 columns wide keeps the per-column working arrays of a block in the cache on
  ! the CPU.
  integer, parameter :: default_niblock = 17 !< Default i block size [nondim].
  integer, parameter :: default_njblock = 1 !< Default j block size [nondim].
#endif
  ! This include declares and sets the variable "version".
# include "version_variable.h"
  character(len=40)  :: mdl = "MOM_kappa_shear"  ! This module's name.

  if (associated(CS)) then
    call MOM_error(WARNING, "kappa_shear_init called with an associated "// &
                            "control structure.")
    return
  endif
  allocate(CS)

  !   The Jackson-Hallberg-Legg shear mixing parameterization uses the following
  ! 6 nondimensional coefficients.  That paper gives 3 best fit parameter sets.
  !    Ri_Crit  Rate    FRi_Curv  K_buoy  TKE_N  TKE_Shear
  ! p1: 0.25    0.089    -0.97     0.82    0.24    0.14
  ! p2: 0.30    0.085    -0.94     0.86    0.26    0.13
  ! p3: 0.35    0.088    -0.89     0.81    0.28    0.12
  !   Future research will reveal how these should be modified to take
  ! subgridscale inhomogeneity into account.

! Set default, read and log parameters
  call get_param(param_file, mdl, "USE_JACKSON_PARAM", kappa_shear_init, default=.false., do_not_log=.true.)
  call log_version(param_file, mdl, version, &
    "Parameterization of shear-driven turbulence following Jackson, Hallberg and Legg, JPO 2008", &
    log_to_all=.true., debugging=kappa_shear_init, all_default=.not.kappa_shear_init)
  call get_param(param_file, mdl, "USE_JACKSON_PARAM", kappa_shear_init, &
                 "If true, use the Jackson-Hallberg-Legg (JPO 2008) "//&
                 "shear mixing parameterization.", default=.false.)
  just_read = .not.kappa_shear_init
  call get_param(param_file, mdl, "VERTEX_SHEAR", CS%KS_at_vertex, &
                 "If true, do the calculations of the shear-driven mixing "//&
                 "at the cell vertices (i.e., the vorticity points).", &
                 default=.false., do_not_log=just_read)
  call get_param(param_file, mdl, "KAPPA_SHEAR_NIBLOCK", CS%niblock, &
                 "The i-direction block size used to hold the per-column working arrays in the "//&
                 "shear-driven mixing calculations.  A setting of 0 dynamically uses the "//&
                 "full computational domain width.", &
                 default=default_niblock, layoutParam=.true.)
  call get_param(param_file, mdl, "KAPPA_SHEAR_NJBLOCK", CS%njblock, &
                 "The j-direction block size used to hold the per-column working arrays in the "//&
                 "shear-driven mixing calculations.  A setting of 0 dynamically uses the "//&
                 "full computational domain height.", &
                 default=default_njblock, layoutParam=.true.)
  if (CS%niblock < 0) call MOM_error(FATAL, "KAPPA_SHEAR_NIBLOCK must be nonnegative; "//&
                                            "use 0 to select the full computational domain.")
  if (CS%njblock < 0) call MOM_error(FATAL, "KAPPA_SHEAR_NJBLOCK must be nonnegative; "//&
                                            "use 0 to select the full computational domain.")
  call get_param(param_file, mdl, "ENABLE_BUGS_BY_DEFAULT", enable_bugs, &
                 default=.true., do_not_log=.true.)  ! This is logged from MOM.F90.
  call get_param(param_file, mdl, "VERTEX_SHEAR_VISCOSITY_BUG", CS%VS_viscosity_bug, &
                 "If true, use a bug in vertex shear that zeros out viscosities at "//&
                 "vertices on coastlines.", &
                 default=enable_bugs, do_not_log=just_read.or.(.not.CS%KS_at_vertex))
  call get_param(param_file, mdl, "OBC_NUMBER_OF_SEGMENTS", number_of_OBC_segments, &
                 default=0, do_not_log=.true.)
  call get_param(param_file, mdl, "VERTEX_SHEAR_OBC_BUG", CS%vertex_shear_OBC_bug, &
                 "If false, use extra masking when interpolating thicknesses to velocity "//&
                 "points for setting up the shear velocities at vertices to avoid using "//&
                 "external thicknesses at open boundaries.  When OBCs are not in use, "//&
                 "this parameter does not change answers, but true is more efficient.", &
                 default=enable_bugs, &
                 do_not_log=just_read.or.(.not.CS%KS_at_vertex).or.(number_of_OBC_segments<=0))
                 ! Use OBC settings to set the default for VERTEX_SHEAR_OBC_BUG?
  call get_param(param_file, mdl, "VERTEX_SHEAR_GEOMETRIC_MEAN", CS%VS_GeometricMean, &
                 "If true, use a geometric mean for moving diffusivity from "//&
                 "vertices to tracer points.  False uses algebraic mean.", &
                 default=.false., do_not_log=just_read.or.(.not.CS%KS_at_vertex))
  call get_param(param_file, mdl, "VERTEX_SHEAR_THICKNESS_MEAN", CS%VS_ThicknessMean, &
                 "If true, apply thickness weighting to horizontal averagings of diffusivity "//&
                 "to tracer points in the kappa shear solver.", &
                 default=.false.)
  if (CS%VS_GeometricMean) then
    call get_param(param_file, mdl, "VERTEX_SHEAR_GEOMETRIC_MEAN_KDMIN", &
                   CS%VS_GeoMean_Kdmin, "If using the geometric mean in vertex shear, "//&
                   "use this minimum value for Kd. This is an ad-hoc parameter, the "//&
                   "diffusivities on the edge of shear regions are sensitive to the choice.",&
                   units="m2 s-1", default=0.0, scale=GV%m2_s_to_HZ_T, do_not_log=just_read)
  endif
  call get_param(param_file, mdl, "RINO_CRIT", CS%RiNo_crit, &
                 "The critical Richardson number for shear mixing.", &
                 units="nondim", default=0.25, do_not_log=just_read)
  call get_param(param_file, mdl, "SHEARMIX_RATE", CS%Shearmix_rate, &
                 "A nondimensional rate scale for shear-driven entrainment. "//&
                 "Jackson et al find values in the range of 0.085-0.089.", &
                 units="nondim", default=0.089, do_not_log=just_read)
  call get_param(param_file, mdl, "MAX_RINO_IT", CS%max_RiNo_it, &
                 "The maximum number of iterations that may be used to "//&
                 "estimate the Richardson number driven mixing.", &
                 units="nondim", default=50, do_not_log=just_read)
  call get_param(param_file, mdl, "KD", KD_normal, &
                 units="m2 s-1", scale=US%m2_s_to_Z2_T, default=0.0, do_not_log=.true.)
  kappa_0_default = max(Kd_normal, 1.0e-7*US%m2_s_to_Z2_T)
  call get_param(param_file, mdl, "KD_KAPPA_SHEAR_0", CS%kappa_0, &
                 "The background diffusivity that is used to smooth the "//&
                 "density and shear profiles before solving for the "//&
                 "diffusivities.  The default is the greater of KD and 1e-7 m2 s-1.", &
                 units="m2 s-1", default=kappa_0_default*US%Z2_T_to_m2_s, scale=GV%m2_s_to_HZ_T, &
                 do_not_log=just_read)
  call get_param(param_file, mdl, "KD_SEED_KAPPA_SHEAR", CS%kappa_seed, &
                 "A moderately large seed value of diapycnal diffusivity that is used as a "//&
                 "starting turbulent diffusivity in the iterations to find an energetically "//&
                 "constrained solution for the shear-driven diffusivity.", &
                 units="m2 s-1", default=1.0, scale=GV%m2_s_to_HZ_T)
  call get_param(param_file, mdl, "KD_TRUNC_KAPPA_SHEAR", CS%kappa_trunc, &
                 "The value of shear-driven diffusivity that is considered negligible "//&
                 "and is rounded down to 0. The default is 1% of KD_KAPPA_SHEAR_0.", &
                 units="m2 s-1", default=0.01*CS%kappa_0*GV%HZ_T_to_m2_s, scale=GV%m2_s_to_HZ_T, &
                 do_not_log=just_read)
  call get_param(param_file, mdl, "FRI_CURVATURE", CS%FRi_curvature, &
                 "The nondimensional curvature of the function of the "//&
                 "Richardson number in the kappa source term in the "//&
                 "Jackson et al. scheme.", units="nondim", default=-0.97, do_not_log=just_read)
  call get_param(param_file, mdl, "TKE_N_DECAY_CONST", CS%C_N, &
                 "The coefficient for the decay of TKE due to "//&
                 "stratification (i.e. proportional to N*tke). "//&
                 "The values found by Jackson et al. are 0.24-0.28.", &
                 units="nondim", default=0.24, do_not_log=just_read)
!  call get_param(param_file, mdl, "LAYER_KAPPA_STAGGER", CS%layer_stagger, &
!                 default=.false., do_not_log=just_read)
  call get_param(param_file, mdl, "TKE_SHEAR_DECAY_CONST", CS%C_S, &
                 "The coefficient for the decay of TKE due to shear (i.e. "//&
                 "proportional to |S|*tke). The values found by Jackson "//&
                 "et al. are 0.14-0.12.", units="nondim", default=0.14, do_not_log=just_read)
  call get_param(param_file, mdl, "KAPPA_BUOY_SCALE_COEF", CS%lambda, &
                 "The coefficient for the buoyancy length scale in the "//&
                 "kappa equation.  The values found by Jackson et al. are "//&
                 "in the range of 0.81-0.86.", units="nondim", default=0.82, do_not_log=just_read)
  call get_param(param_file, mdl, "KAPPA_N_OVER_S_SCALE_COEF2", CS%lambda2_N_S, &
                 "The square of the ratio of the coefficients of the "//&
                 "buoyancy and shear scales in the diffusivity equation, "//&
                 "Set this to 0 (the default) to eliminate the shear scale. "//&
                 "This is only used if USE_JACKSON_PARAM is true.", &
                 units="nondim", default=0.0, do_not_log=just_read)
  call get_param(param_file, mdl, "LZ_RESCALE", CS%lz_rescale, &
                 "A coefficient to rescale the distance to the nearest solid boundary. "//&
                 "This adjustment is to account for regions where 3 dimensional turbulence "//&
                 "prevents the growth of shear instabilities [nondim].", &
                 units="nondim", default=1.0)
  call get_param(param_file, mdl, "KAPPA_SHEAR_TOL_ERR", CS%kappa_tol_err, &
                 "The fractional error in kappa that is tolerated. "//&
                 "Iteration stops when changes between subsequent "//&
                 "iterations are smaller than this everywhere in a "//&
                 "column.  The peak diffusivities usually converge most "//&
                 "rapidly, and have much smaller errors than this.", &
                 units="nondim", default=0.1, do_not_log=just_read)
  call get_param(param_file, mdl, "TKE_BACKGROUND", CS%TKE_bg, &
                 "A background level of TKE used in the first iteration "//&
                 "of the kappa equation.  TKE_BACKGROUND could be 0.", &
                 units="m2 s-2", default=0.0, scale=US%m_to_Z**2*US%T_to_s**2)
  call get_param(param_file, mdl, "KAPPA_SHEAR_ELIM_MASSLESS", CS%eliminate_massless, &
                 "If true, massless layers are merged with neighboring "//&
                 "massive layers in this calculation.  The default is "//&
                 "true and I can think of no good reason why it should "//&
                 "be false. This is only used if USE_JACKSON_PARAM is true.", &
                 default=.true., do_not_log=just_read)
  call get_param(param_file, mdl, "MAX_KAPPA_SHEAR_IT", CS%max_KS_it, &
                 "The maximum number of iterations that may be used to "//&
                 "estimate the time-averaged diffusivity.", &
                 default=13, do_not_log=just_read)
  call get_param(param_file, mdl, "PRANDTL_TURB", CS%Prandtl_turb, &
                 "The turbulent Prandtl number applied to shear instability.", &
                 units="nondim", default=1.0, do_not_log=just_read)
  call get_param(param_file, mdl, "VEL_UNDERFLOW", CS%vel_underflow, &
                 "A negligibly small velocity magnitude below which velocity components are set "//&
                 "to 0.  A reasonable value might be 1e-30 m/s, which is less than an "//&
                 "Angstrom divided by the age of the universe.", &
                 units="m s-1", default=0.0, scale=US%m_s_to_L_T, do_not_log=just_read)
  call get_param(param_file, mdl, "KAPPA_SHEAR_MAX_KAP_SRC_CHG", CS%kappa_src_max_chg, &
                 "The maximum permitted increase in the kappa source within an iteration relative "//&
                 "to the local source; this must be greater than 1.  The lower limit for the "//&
                 "permitted fractional decrease is (1 - 0.5/kappa_src_max_chg).  These limits "//&
                 "could perhaps be made dynamic with an improved iterative solver.", &
                 default=10.0, units="nondim", do_not_log=just_read)

  call get_param(param_file, mdl, "DEBUG", CS%debug, &
                 "If true, write out verbose debugging data.", &
                 default=.false., debuggingParam=.true., do_not_log=just_read)
  call get_param(param_file, mdl, "DEBUG_KAPPA_SHEAR", debug_shear, &
                 "If true, write debugging data for the kappa-shear code.", &
                 default=.false., debuggingParam=.true., do_not_log=.true.)
  if (debug_shear) CS%debug = .true.
  call get_param(param_file, mdl, "KAPPA_SHEAR_VERTEX_PSURF_BUG", CS%psurf_bug, &
                 "If true, do a simple average of the cell surface pressures to get a pressure "//&
                 "at the corner if VERTEX_SHEAR=True.  Otherwise mask out any land points in "//&
                 "the average.", default=.false., do_not_log=(just_read .or. (.not.CS%KS_at_vertex)))

  call get_param(param_file, mdl, "KAPPA_SHEAR_ITER_BUG", CS%dKdQ_iteration_bug, &
                 "If true, use an older, dimensionally inconsistent estimate of the "//&
                 "derivative of diffusivity with energy in the Newton's method iteration.  "//&
                 "The bug causes undercorrections when dz > 1 m.", default=.false., do_not_log=just_read)
  call get_param(param_file, mdl, "KAPPA_SHEAR_ALL_LAYER_TKE_BUG", CS%all_layer_TKE_bug, &
                 "If true, report back the latest estimate of TKE instead of the time average "//&
                 "TKE when there is mass in all layers.  Otherwise always report the time "//&
                 "averaged TKE, as is currently done when there are some massless layers.", &
                 default=.false., do_not_log=just_read)
  call get_param(param_file, mdl, "USE_RESTRICTIVE_TOLERANCE_CHECK", CS%restrictive_tolerance_check, &
                 "If true, uses the more restrictive tolerance check to determine if a timestep "//&
                 "is acceptable for the KS_it outer iteration loop.  False uses the original less "//&
                 "restrictive check.", default=.false., do_not_log=just_read)
!    id_clock_KQ = cpu_clock_id('Ocean KS kappa_shear', grain=CLOCK_ROUTINE)
!    id_clock_avg = cpu_clock_id('Ocean KS avg', grain=CLOCK_ROUTINE)
!    id_clock_project = cpu_clock_id('Ocean KS project', grain=CLOCK_ROUTINE)
!    id_clock_setup = cpu_clock_id('Ocean KS setup', grain=CLOCK_ROUTINE)

  CS%nkml = 1
  if (GV%nkml>0) then
    call get_param(param_file, mdl, "KAPPA_SHEAR_MERGE_ML",merge_mixedlayer, &
                 "If true, combine the mixed layers together before solving the "//&
                 "kappa-shear equations.", default=.true., do_not_log=just_read)
    if (merge_mixedlayer) CS%nkml = GV%nkml
  endif

! Forego remainder of initialization if not using this scheme
  if (.not. kappa_shear_init) return

  CS%diag => diag

  CS%id_Kd_shear = register_diag_field('ocean_model','Kd_shear', diag%axesTi, Time, &
      'Shear-driven Diapycnal Diffusivity at horizontal tracer points', 'm2 s-1', conversion=GV%HZ_T_to_m2_s)
  if (CS%KS_at_vertex) then
    CS%id_TKE = register_diag_field('ocean_model','TKE_shear', diag%axesBi, Time, &
       'Shear-driven Turbulent Kinetic Energy at horizontal vertices', 'm2 s-2', conversion=US%Z_to_m**2*US%s_to_T**2)
    CS%id_Kd_vertex = register_diag_field('ocean_model','Kd_shear_vertex', diag%axesBi, Time, &
         'Shear-driven Diapycnal Diffusivity at horizontal vertices', 'm2 s-1', conversion=GV%HZ_T_to_m2_s)
    CS%id_S2_init = register_diag_field('ocean_model','S2_shear_in', diag%axesBi, Time, &
         'Interface shear squared at horizontal vertices, as input to kappa-shear', 's-2', conversion=US%s_to_T**2)
    CS%id_N2_init = register_diag_field('ocean_model','N2_shear_in', diag%axesBi, Time, &
         'Interface stratification at horizontal vertices, as input to kappa-shear', 's-2', conversion=US%s_to_T**2)
    CS%id_S2_mean = register_diag_field('ocean_model','S2_shear_mean', diag%axesBi, Time, &
         'Interface shear squared at horizontal vertices, averaged over timestep in kappa-shear', &
         's-2', conversion=US%s_to_T**2)
    CS%id_N2_mean = register_diag_field('ocean_model','N2_shear_mean', diag%axesBi, Time, &
         'Interface stratification at horizontal vertices, averaged over timestep in kappa-shear', &
         's-2', conversion=US%s_to_T**2)
  else
    CS%id_TKE = register_diag_field('ocean_model','TKE_shear', diag%axesTi, Time, &
         'Shear-driven Turbulent Kinetic Energy at horizontal tracer points', &
         'm2 s-2', conversion=US%Z_to_m**2*US%s_to_T**2)
    CS%id_S2_init = register_diag_field('ocean_model','S2_shear_in', diag%axesTi, Time, &
         'Interface shear squared at horizontal tracer points, as input to kappa-shear', 's-2', conversion=US%s_to_T**2)
    CS%id_N2_init = register_diag_field('ocean_model','N2_shear_in', diag%axesTi, Time, &
         'Interface stratification at horizontal tracer points, as input to kappa-shear', &
         's-2', conversion=US%s_to_T**2)
    CS%id_S2_mean = register_diag_field('ocean_model','S2_shear_mean', diag%axesTi, Time, &
         'Interface shear squared at horizontal tracer points, averaged over timestep in kappa-shear', &
         's-2', conversion=US%s_to_T**2)
    CS%id_N2_mean = register_diag_field('ocean_model','N2_shear_mean', diag%axesTi, Time, &
         'Interface stratification at horizontal tracer points, averaged ove timestep in kappa-shear', &
         's-2', conversion=US%s_to_T**2)
  endif

  ! !$omp target enter data map(to: CS)

end function kappa_shear_init

!> This function indicates to other modules whether the Jackson et al shear mixing
!! parameterization will be used without needing to duplicate the log entry.
logical function kappa_shear_is_used(param_file)
  type(param_file_type), intent(in) :: param_file !< A structure to parse for run-time parameters

  ! Local variables
  character(len=40)  :: mdl = "MOM_kappa_shear"  ! This module's name.
  ! This function reads the parameter "USE_JACKSON_PARAM" and returns its value.

  call get_param(param_file, mdl, "USE_JACKSON_PARAM", kappa_shear_is_used, &
                 default=.false., do_not_log=.true.)
end function kappa_shear_is_used

!> This function indicates to other modules whether the Jackson et al shear mixing parameterization
!! will be used at the vertices without needing to duplicate the log entry.  It returns false if
!! the Jackson et al scheme is not used or if it is used via calculations at the tracer points.
logical function kappa_shear_at_vertex(param_file)
  type(param_file_type), intent(in) :: param_file !< A structure to parse for run-time parameters

  ! Local variables
  character(len=40)  :: mdl = "MOM_kappa_shear"  ! This module's name.
  logical :: do_kappa_shear
  ! This function returns true only if the parameters "USE_JACKSON_PARAM" and "VERTEX_SHEAR" are both true.

  kappa_shear_at_vertex = .false.

  call get_param(param_file, mdl, "USE_JACKSON_PARAM", do_kappa_shear, &
                 default=.false., do_not_log=.true.)
  if (do_Kappa_Shear) &
    call get_param(param_file, mdl, "VERTEX_SHEAR", kappa_shear_at_vertex, &
                 "If true, do the calculations of the shear-driven mixing "//&
                 "at the cell vertices (i.e., the vorticity points).", &
                 default=.false., do_not_log=.true.)

end function kappa_shear_at_vertex

!> \namespace mom_kappa_shear
!!
!! By Laura Jackson and Robert Hallberg, 2006-2008
!!
!!   This file contains the subroutines that determine the diapycnal
!! diffusivity driven by resolved shears, as specified by the
!! parameterizations described in Jackson and Hallberg (JPO, 2008).
!!
!!   The technique by which the 6 equations (for kappa, TKE, u, v, T,
!! and S) are solved simultaneously has been dramatically revised
!! from the previous version. The previous version was not converging
!! in some cases, especially near the surface mixed layer, while the
!! revised version does.  The revised version solves for kappa and
!! TKE with shear and stratification fixed, then marches the density
!! and velocities forward with an adaptive (and aggressive) time step
!! in a predictor-corrector-corrector emulation of a trapezoidal
!! scheme.  Run-time-settable parameters determine the tolerance to
!! which the kappa and TKE equations are solved and the minimum time
!! step that can be taken.

end module MOM_kappa_shear
