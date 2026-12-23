! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0
#include "do_concurrent_compat.h"

!> Regrid columns for the continuous isopycnal (rho) coordinate
module coord_rho

use MOM_error_handler, only : MOM_error, FATAL
use MOM_remapping,     only : remapping_CS, remapping_core_h
use MOM_EOS,           only : EOS_type, calculate_density
use regrid_interp,     only : interp_CS_type, build_and_interpolate_grid, DEGREE_MAX
use regrid_interp,     only : build_and_interpolate_grid_block

implicit none ; private

!> Control structure containing required parameters for the rho coordinate
type, public :: rho_CS ; private

  !> Number of layers
  integer :: nk

  !> Minimum thickness allowed for layers, often in [H ~> m or kg m-2]
  real :: min_thickness = 0.

  !> Reference pressure for density calculations [R L2 T-2 ~> Pa]
  real :: ref_pressure

  !> If true, integrate for interface positions from the top downward.
  !! If false, integrate from the bottom upward, as does the rest of the model.
  logical :: integrate_downward_for_e = .false.

  !> Nominal density of interfaces [R ~> kg m-3]
  real, allocatable, dimension(:) :: target_density

  !> Interpolation control structure
  type(interp_CS_type) :: interp_CS
end type rho_CS

public init_coord_rho, set_rho_params, build_rho_block, old_inflate_layers_1d, end_coord_rho

contains

!> Initialise a rho_CS with pointers to parameters
subroutine init_coord_rho(CS, nk, ref_pressure, target_density, interp_CS)
  type(rho_CS),         pointer    :: CS !< Unassociated pointer to hold the control structure
  integer,              intent(in) :: nk !< Number of layers in the grid
  real,                 intent(in) :: ref_pressure !< Coordinate reference pressure [R L2 T-2 ~> Pa]
  real, dimension(:),   intent(in) :: target_density !< Nominal density of interfaces [R ~> kg m-3]
  type(interp_CS_type), intent(in) :: interp_CS !< Controls for interpolation

  if (associated(CS)) call MOM_error(FATAL, "init_coord_rho: CS already associated!")
  allocate(CS)
  allocate(CS%target_density(nk+1))

  CS%nk                = nk
  CS%ref_pressure      = ref_pressure
  CS%target_density(:) = target_density(:)
  CS%interp_CS         = interp_CS

end subroutine init_coord_rho

!> This subroutine deallocates memory in the control structure for the coord_rho module
subroutine end_coord_rho(CS)
  type(rho_CS), pointer :: CS !< Coordinate control structure

  ! nothing to do
  if (.not. associated(CS)) return
  deallocate(CS%target_density)
  deallocate(CS)
end subroutine end_coord_rho

!> This subroutine can be used to set the parameters for the coord_rho module
subroutine set_rho_params(CS, min_thickness, integrate_downward_for_e, interp_CS, ref_pressure)
  type(rho_CS),      pointer    :: CS !< Coordinate control structure
  real,    optional, intent(in) :: min_thickness !< Minimum allowed thickness [H ~> m or kg m-2]
  logical, optional, intent(in) :: integrate_downward_for_e !< If true, integrate for interface
                                      !! positions from the top downward.  If false, integrate
                                      !! from the bottom upward, as does the rest of the model.
  real,    optional, intent(in) :: ref_pressure     !< The reference pressure for density-dependent
                                                    !! coordinates [R L2 T-2 ~> Pa]

  type(interp_CS_type), optional, intent(in) :: interp_CS !< Controls for interpolation

  if (.not. associated(CS)) call MOM_error(FATAL, "set_rho_params: CS not associated")

  if (present(min_thickness)) CS%min_thickness = min_thickness
  if (present(integrate_downward_for_e)) CS%integrate_downward_for_e = integrate_downward_for_e
  if (present(interp_CS)) CS%interp_CS = interp_CS
  if (present(ref_pressure)) CS%ref_pressure = ref_pressure
end subroutine set_rho_params

!> Build rho coordinate columns for a block of columns
!!
!! 1. Density profiles are calculated on the source grid.
!! 2. Positions of target densities (for interfaces) are found by interpolation.
subroutine build_rho_block(CS, nib, njb, iie, jje, do_ij, nz, depth, h, T, S, eqn_of_state, z_interface, &
                           h_neglect, h_neglect_edge, not_found)
  type(rho_CS),   intent(in)    :: CS  !< coord_rho control structure
  integer,        intent(in)    :: nib !< The first dimension of the block arrays
  integer,        intent(in)    :: njb !< The second dimension of the block arrays
  integer,        intent(in)    :: iie !< The number of columns of this block in the first dimension
  integer,        intent(in)    :: jje !< The number of columns of this block in the second dimension
  logical,        intent(in)    :: do_ij(nib,njb) !< True for the columns to work on
  integer,        intent(in)    :: nz  !< Number of levels on source grid (i.e. length of  h, T, S)
  real,           intent(in)    :: depth(nib,njb) !< Depth of ocean bottom (positive downward) [H ~> m or kg m-2]
  real,           intent(in)    :: h(nib,njb,nz) !< Layer thicknesses [H ~> m or kg m-2]
  real,           intent(in)    :: T(nib,njb,nz) !< Temperature for source columns [C ~> degC]
  real,           intent(in)    :: S(nib,njb,nz) !< Salinity for source columns [S ~> ppt]
  type(EOS_type), intent(in)    :: eqn_of_state  !< Equation of state structure
  real,           intent(inout) :: z_interface(nib,njb,CS%nk+1) !< Absolute positions of interfaces
                                                 !! [H ~> m or kg m-2]
  real,           intent(in)    :: h_neglect     !< A negligibly small width for the purpose
                                                 !! of cell reconstructions [H ~> m or kg m-2]
  real, optional, intent(in)    :: h_neglect_edge !< A negligibly small width for the purpose
                                                 !! of edge value calculations [H ~> m or kg m-2]
  logical,        intent(out)   :: not_found     !< True if a target density could not be found in a
                                                 !! column, the error that get_polynomial_coordinate reports

  ! Local variables
  integer :: mapping(nib,njb,nz)  ! The indices of the non-vanished layers
  integer :: nonzero(nib,njb)     ! The numbers of non-vanished layers
  real :: pres(nib,njb,nz)        ! Pressures used to calculate density [R L2 T-2 ~> Pa]
  real :: h_nv(nib,njb,nz)        ! Thicknesses of non-vanishing layers [H ~> m or kg m-2]
  real :: densities(nib,njb,nz)   ! Layer density [R ~> kg m-3]
  real :: xTmp(nib,njb,nz+1)      ! Temporary positions [H ~> m or kg m-2]
  real :: h_new(nib,njb,CS%nk)    ! New thicknesses [H ~> m or kg m-2]
  real :: x1(nib,njb,CS%nk+1)     ! Interface heights [H ~> m or kg m-2]
  real :: target_density(CS%nk+1) ! Nominal density of interfaces [R ~> kg m-3]
  logical :: do_interp(nib,njb)   ! True for the columns with more than one non-vanished layer
  integer :: EOSdom(3,2)          ! The block domain for the equation of state
  real :: h_k                     ! The thickness of a layer, or 0 if it is not used [H ~> m or kg m-2]
  integer :: nk, n0max, ii, jj, k

  nk = CS%nk
  target_density(:) = CS%target_density(:)
  not_found = .false.

  !$omp target enter data map(to: target_density)
  !$omp target enter data map(alloc: mapping, nonzero, pres, h_nv, densities, xTmp, h_new, x1, do_interp)

  ! Construct source column with vanished layers removed (stored in h_nv)
  call copy_finite_thicknesses_block(nib, njb, iie, jje, do_ij, nz, h, CS%min_thickness, nonzero, h_nv, mapping)

  n0max = 0
  do concurrent (jj=1:jje, ii=1:iie) DO_LOCALITY(reduce(max:n0max))
    do_interp(ii,jj) = do_ij(ii,jj) .and. (nonzero(ii,jj) > 1)
    if (do_interp(ii,jj)) n0max = max(n0max, nonzero(ii,jj))
  enddo

  if (n0max > 1) then
    do concurrent (jj=1:jje, ii=1:iie)
      xTmp(ii,jj,1) = 0.0
    enddo
    do concurrent (jj=1:jje)
      do k = 1,n0max
        do concurrent (ii=1:iie) DO_LOCALITY(local(h_k))
          h_k = 0.0 ; if (do_interp(ii,jj) .and. (k <= nonzero(ii,jj))) h_k = h_nv(ii,jj,k)
          xTmp(ii,jj,k+1) = xTmp(ii,jj,k) + h_k
        enddo
      enddo
    enddo

    ! Compute densities on source column
    do concurrent (k=1:nz, jj=1:jje, ii=1:iie)
      pres(ii,jj,k) = CS%ref_pressure
    enddo
    EOSdom(1,1) = 1 ; EOSdom(1,2) = iie
    EOSdom(2,1) = 1 ; EOSdom(2,2) = jje
    EOSdom(3,1) = 1 ; EOSdom(3,2) = nz
    call calculate_density(T, S, pres, densities, eqn_of_state, EOSdom)
    ! The non-vanished layers are compacted in place, which works because mapping(k) >= k.
    do concurrent (jj=1:jje)
      do k = 1,n0max
        do concurrent (ii=1:iie, do_interp(ii,jj) .and. (k <= nonzero(ii,jj)))
          densities(ii,jj,k) = densities(ii,jj,mapping(ii,jj,k))
        enddo
      enddo
    enddo

    ! Based on source column density profile, interpolate to generate a new grid
    call build_and_interpolate_grid_block(CS%interp_CS, nib, njb, iie, jje, do_interp, nz, nonzero, n0max, &
                                          densities, h_nv, xTmp, target_density, nk, h_new, x1, &
                                          h_neglect, h_neglect_edge, not_found)

    ! Inflate vanished layers
    call old_inflate_layers_block(nib, njb, iie, jje, do_interp, CS%min_thickness, nk, h_new)

    ! Comment: The following adjustment of h_new, and re-calculation of h_new via x1 needs to be removed
    do concurrent (jj=1:jje)
      do concurrent (ii=1:iie)
        x1(ii,jj,1) = 0.0
      enddo
      do k = 1,nk
        do concurrent (ii=1:iie)
          x1(ii,jj,k+1) = x1(ii,jj,k) + h_new(ii,jj,k)
        enddo
      enddo
    enddo
    do concurrent (k=1:nk, jj=1:jje, ii=1:iie)
      h_new(ii,jj,k) = x1(ii,jj,k+1) - x1(ii,jj,k)
    enddo
  else
    do concurrent (k=1:nk, jj=1:jje, ii=1:iie)
      h_new(ii,jj,k) = 0.
    enddo
  endif

  ! Columns with at most one non-vanished layer, where h_new is 0 so far
  if (nz == nk) then
    do concurrent (k=1:nk, jj=1:jje, ii=1:iie) DO_LOCALITY(local(h_k))
      h_k = 0.0 ; if (do_ij(ii,jj) .and. .not.do_interp(ii,jj)) h_k = h(ii,jj,k) ! This keeps old behavior
      h_new(ii,jj,k) = h_new(ii,jj,k) + h_k
    enddo
  else
    do concurrent (jj=1:jje, ii=1:iie, do_ij(ii,jj) .and. .not.do_interp(ii,jj))
      h_new(ii,jj,1) = h(ii,jj,1)
    enddo
  endif

  ! Return interface positions
  if (CS%integrate_downward_for_e) then
    ! Remapping is defined integrating from zero
    do concurrent (jj=1:jje)
      do concurrent (ii=1:iie)
        z_interface(ii,jj,1) = 0.
      enddo
      do k = 1,nk
        do concurrent (ii=1:iie)
          z_interface(ii,jj,k+1) = z_interface(ii,jj,k) - h_new(ii,jj,k)
        enddo
      enddo
    enddo
  else
    ! The rest of the model defines grids integrating up from the bottom
    do concurrent (jj=1:jje)
      do concurrent (ii=1:iie)
        z_interface(ii,jj,nk+1) = 0. ; if (do_ij(ii,jj)) z_interface(ii,jj,nk+1) = -depth(ii,jj)
      enddo
      do k = nk,1,-1
        do concurrent (ii=1:iie)
          z_interface(ii,jj,k) = z_interface(ii,jj,k+1) + h_new(ii,jj,k)
        enddo
      enddo
    enddo
  endif

  !$omp target exit data map(release: mapping, nonzero, pres, h_nv, densities, xTmp, h_new, x1, do_interp)
  !$omp target exit data map(release: target_density)

end subroutine build_rho_block

!### build_rho_column_iteratively is never used or called.

!> Iteratively build a rho coordinate column
!!
!! The algorithm operates as follows within each column:
!!
!! 1. Given T & S within each layer, the layer densities are computed.
!! 2. Based on these layer densities, a global density profile is reconstructed
!!    (this profile is monotonically increasing and may be discontinuous)
!! 3. The new grid interfaces are determined based on the target interface
!!    densities.
!! 4. T & S are remapped onto the new grid.
!! 5. Return to step 1 until convergence or until the maximum number of
!!    iterations is reached, whichever comes first.
subroutine build_rho_column_iteratively(CS, remapCS, nz, depth, h, T, S, eqn_of_state, &
                                        zInterface, h_neglect, h_neglect_edge, dev_tol)
  type(rho_CS),          intent(in)    :: CS !< Regridding control structure
  type(remapping_CS),    intent(in)    :: remapCS !< Remapping parameters and options
  integer,               intent(in)    :: nz !< Number of levels
  real,                  intent(in)    :: depth !< Depth of ocean bottom [Z ~> m]
  real, dimension(nz),   intent(in)    :: h  !< Layer thicknesses in Z coordinates [Z ~> m]
  real, dimension(nz),   intent(in)    :: T  !< T for column [C ~> degC]
  real, dimension(nz),   intent(in)    :: S  !< S for column [S ~> ppt]
  type(EOS_type),        intent(in)    :: eqn_of_state !< Equation of state structure
  real, dimension(nz+1), intent(inout) :: zInterface !< Absolute positions of interfaces [Z ~> m]
  real,                  intent(in)    :: h_neglect !< A negligibly small width for the
                                             !! purpose of cell reconstructions
                                             !! in the same units as h [Z ~> m]
  real,        optional, intent(in)    :: h_neglect_edge !< A negligibly small width
                                             !! for the purpose of edge value calculations
                                             !! in the same units as h [Z ~> m]
  real,        optional, intent(in)    :: dev_tol !< The tolerance for the deviation between
                                             !! successive grids for determining when the
                                             !! iterative solver has converged [Z ~> m]

  ! Local variables
  real, dimension(nz+1) :: x0, x1, xTmp ! Temporary interface heights [Z ~> m]
  real, dimension(nz) :: pres       ! The pressure used in the equation of state [R L2 T-2 ~> Pa].
  real, dimension(nz) :: densities  ! Layer densities [R ~> kg m-3]
  real, dimension(nz) :: T_tmp, S_tmp ! A temporary profile of temperature [C ~> degC] and salinity [S ~> ppt].
  real, dimension(nz) :: h0, h1, hTmp ! Temporary thicknesses [Z ~> m]
  real :: deviation            ! When iterating to determine the final grid, this is the
                               ! deviation between two successive grids [Z ~> m].
  real :: deviation_tol        ! Deviation tolerance between succesive grids in
                               ! regridding iterations [Z ~> m]
  real :: threshold            ! The minimum thickness for a layer to be considered to exist [Z ~> m]
  integer, dimension(nz) :: mapping ! The indices of the massive layers in the initial column.
  integer :: k, m, count_nonzero_layers

  !  Maximum number of regridding iterations
  integer, parameter :: NB_REGRIDDING_ITERATIONS = 1

  threshold = CS%min_thickness
  pres(:) = CS%ref_pressure
  T_tmp(:) = T(:)
  S_tmp(:) = S(:)
  h0(:) = h(:)

  ! Start iterations to build grid
  m = 1
  deviation_tol = 1.0e-15*depth ; if (present(dev_tol)) deviation_tol = dev_tol

  do m=1,NB_REGRIDDING_ITERATIONS

    ! Construct column with vanished layers removed
    call copy_finite_thicknesses(nz, h0, threshold, count_nonzero_layers, hTmp, mapping)
    if ( count_nonzero_layers <= 1 ) then
      h1(:) = h0(:)
      exit  ! stop iterations here
    endif

    xTmp(1) = 0.0
    do k = 1,count_nonzero_layers
      xTmp(k+1) = xTmp(k) + hTmp(k)
    enddo

    ! Compute densities within current water column
    call calculate_density(T_tmp, S_tmp, pres, densities, eqn_of_state)

    do k = 1,count_nonzero_layers
      densities(k) = densities(mapping(k))
    enddo

    ! One regridding iteration
    ! Based on global density profile, interpolate to generate a new grid
    call build_and_interpolate_grid(CS%interp_CS, densities, count_nonzero_layers, &
         hTmp, xTmp, CS%target_density, nz, h1, x1, h_neglect, h_neglect_edge)

    call old_inflate_layers_1d( CS%min_thickness, nz, h1 )
    x1(1) = 0.0 ; do k = 1,nz ; x1(k+1) = x1(k) + h1(k) ; enddo

    ! Remap T and S from previous grid to new grid
    do k = 1,nz
      h1(k) = x1(k+1) - x1(k)
    enddo

    call remapping_core_h(remapCS, nz, h0, S, nz, h1, S_tmp)

    call remapping_core_h(remapCS, nz, h0, T, nz, h1, T_tmp)

    ! Compute the deviation between two successive grids
    deviation = 0.0
    x0(1) = 0.0
    x1(1) = 0.0
    do k = 2,nz
      x0(k) = x0(k-1) + h0(k-1)
      x1(k) = x1(k-1) + h1(k-1)
      deviation = deviation + (x0(k)-x1(k))**2
    enddo
    deviation = sqrt( deviation / (nz-1) )

    if ( deviation <= deviation_tol ) exit

    ! Copy final grid onto start grid for next iteration
    h0(:) = h1(:)
  enddo ! end regridding iterations

  if (CS%integrate_downward_for_e) then
    zInterface(1) = 0.
    do k = 1,nz
      zInterface(k+1) = zInterface(k) - h1(k)
      ! Adjust interface position to accommodate inflating layers
      ! without disturbing the interface above
    enddo
  else
    ! The rest of the model defines grids integrating up from the bottom
    zInterface(nz+1) = -depth
    do k = nz,1,-1
      zInterface(k) = zInterface(k+1) + h1(k)
      ! Adjust interface position to accommodate inflating layers
      ! without disturbing the interface above
    enddo
  endif

end subroutine build_rho_column_iteratively

!> Copy column thicknesses with vanished layers removed
!!
!! This should be replaced with copy_finite_thicknesses_block.  It is only here because
!! build_rho_column_iteratively uses it.
subroutine copy_finite_thicknesses(nk, h_in, thresh, nout, h_out, mapping)
  integer,                intent(in)  :: nk      !< Number of layer for h_in, T_in, S_in
  real, dimension(nk),    intent(in)  :: h_in    !< Thickness of input column [H ~> m or kg m-2] or [Z ~> m]
  real,                   intent(in)  :: thresh  !< Thickness threshold defining vanished
                                                 !! layers [H ~> m or kg m-2] or [Z ~> m]
  integer,                intent(out) :: nout    !< Number of non-vanished layers
  real, dimension(nk),    intent(out) :: h_out   !< Thickness of output column [H ~> m or kg m-2] or [Z ~> m]
  integer, dimension(nk), intent(out) :: mapping !< Index of k-out corresponding to k-in
  ! Local variables
  integer :: k, k_thickest
  real :: thickness_in_vanished ! Summed thicknesses in discarded layers [H ~> m or kg m-2] or [Z ~> m]
  real :: thickest_h_out        ! Thickness of the thickest layer [H ~> m or kg m-2] or [Z ~> m]

  ! Build up new grid
  nout = 0
  thickness_in_vanished = 0.0
  thickest_h_out = h_in(1)
  k_thickest = 1
  do k = 1, nk
    mapping(k) = nout ! Note k>=nout always
    h_out(k) = 0.  ! Make sure h_out is set everywhere
    if (h_in(k) > thresh) then
      ! For non-vanished layers
      nout = nout + 1
      mapping(nout) = k
      h_out(nout) = h_in(k)
      if (h_out(nout) > thickest_h_out) then
        thickest_h_out = h_out(nout)
        k_thickest = nout
      endif
    else
      ! Add up mass in vanished layers
      thickness_in_vanished = thickness_in_vanished + h_in(k)
    endif
  enddo

  ! No finite layers
  if (nout <= 1) return

  ! Adjust for any lost volume in vanished layers
  h_out(k_thickest) = h_out(k_thickest) + thickness_in_vanished

end subroutine copy_finite_thicknesses

!> Copy column thicknesses with vanished layers removed for a block of columns, as in
!! copy_finite_thicknesses
subroutine copy_finite_thicknesses_block(nib, njb, iie, jje, do_ij, nk, h_in, thresh, nout, h_out, mapping)
  integer, intent(in)  :: nib  !< The first dimension of the block arrays
  integer, intent(in)  :: njb  !< The second dimension of the block arrays
  integer, intent(in)  :: iie  !< The number of columns of this block in the first dimension
  integer, intent(in)  :: jje  !< The number of columns of this block in the second dimension
  logical, intent(in)  :: do_ij(nib,njb)       !< True for the columns to work on
  integer, intent(in)  :: nk                   !< Number of layer for h_in
  real,    intent(in)  :: h_in(nib,njb,nk)     !< Thickness of input columns [H ~> m or kg m-2] or [Z ~> m]
  real,    intent(in)  :: thresh               !< Thickness threshold defining vanished
                                               !! layers [H ~> m or kg m-2] or [Z ~> m]
  integer, intent(out) :: nout(nib,njb)        !< Number of non-vanished layers
  real,    intent(out) :: h_out(nib,njb,nk)    !< Thickness of output columns [H ~> m or kg m-2] or [Z ~> m]
  integer, intent(out) :: mapping(nib,njb,nk)  !< Index of k-out corresponding to k-in
  ! Local variables
  real    :: thickness_in_vanished(nib,njb) ! Summed thicknesses in discarded layers [H ~> m or kg m-2] or [Z ~> m]
  real    :: thickest_h_out(nib,njb)        ! Thickness of the thickest layer [H ~> m or kg m-2] or [Z ~> m]
  integer :: k_thickest(nib,njb)            ! The index of the thickest layer
  real    :: h_van                          ! The thickness of a vanished layer, or 0 [H ~> m or kg m-2] or [Z ~> m]
  integer :: ii, jj, k

  !$omp target enter data map(alloc: thickness_in_vanished, thickest_h_out, k_thickest)

  ! Build up new grid
  do concurrent (jj=1:jje)
    do concurrent (ii=1:iie)
      nout(ii,jj) = 0
      thickness_in_vanished(ii,jj) = 0.0
      thickest_h_out(ii,jj) = 0.0 ; if (do_ij(ii,jj)) thickest_h_out(ii,jj) = h_in(ii,jj,1)
      k_thickest(ii,jj) = 1
    enddo
    do k = 1, nk
      do concurrent (ii=1:iie) DO_LOCALITY(local(h_van))
        mapping(ii,jj,k) = nout(ii,jj) ! Note k>=nout always
        h_out(ii,jj,k) = 0.  ! Make sure h_out is set everywhere
        ! Add up mass in vanished layers
        h_van = 0.0
        if (do_ij(ii,jj)) then ; if (.not.(h_in(ii,jj,k) > thresh)) h_van = h_in(ii,jj,k) ; endif
        thickness_in_vanished(ii,jj) = thickness_in_vanished(ii,jj) + h_van
      enddo
      do concurrent (ii=1:iie, do_ij(ii,jj))
        if (h_in(ii,jj,k) > thresh) then
          ! For non-vanished layers
          nout(ii,jj) = nout(ii,jj) + 1
          mapping(ii,jj,nout(ii,jj)) = k
          h_out(ii,jj,nout(ii,jj)) = h_in(ii,jj,k)
          if (h_in(ii,jj,k) > thickest_h_out(ii,jj)) then
            thickest_h_out(ii,jj) = h_in(ii,jj,k)
            k_thickest(ii,jj) = nout(ii,jj)
          endif
        endif
      enddo
    enddo
  enddo

  ! Adjust for any lost volume in vanished layers, unless there are no finite layers
  do concurrent (jj=1:jje, ii=1:iie, do_ij(ii,jj) .and. (nout(ii,jj) > 1))
    h_out(ii,jj,k_thickest(ii,jj)) = h_out(ii,jj,k_thickest(ii,jj)) + thickness_in_vanished(ii,jj)
  enddo

  !$omp target exit data map(release: thickness_in_vanished, thickest_h_out, k_thickest)

end subroutine copy_finite_thicknesses_block

!------------------------------------------------------------------------------
!> Inflate vanished layers to finite (nonzero) width
subroutine old_inflate_layers_1d( min_thickness, nk, h )

  ! Argument
  real,               intent(in)    :: min_thickness !< Minimum allowed thickness [H ~> m or kg m-2] or other units
  integer,            intent(in)    :: nk  !< Number of layers in the grid
  real, dimension(:), intent(inout) :: h   !< Layer thicknesses [H ~> m or kg m-2] or other units

  ! Local variable
  integer   :: k
  integer   :: k_found
  integer   :: count_nonzero_layers
  real      :: delta         ! An increase to a layer to increase it to the minimum thickness in the
                             ! same units as h, often [H ~> m or kg m-2]
  real      :: correction    ! The accumulated correction that will be applied to the thickest layer
                             ! to give mass conservation in the same units as h, often [H ~> m or kg m-2]
  real      :: maxThickness  ! The thickness of the thickest layer in the same units as h, often [H ~> m or kg m-2]

  ! Count number of nonzero layers
  count_nonzero_layers = 0
  do k = 1,nk
    if ( h(k) > min_thickness ) then
      count_nonzero_layers = count_nonzero_layers + 1
    endif
  enddo

  ! If all layer thicknesses are greater than the threshold, exit routine
  if ( count_nonzero_layers == nk ) return

  ! If all thicknesses are zero, inflate them all and exit
  if ( count_nonzero_layers == 0 ) then
    do k = 1,nk
      h(k) = min_thickness
    enddo
    return
  endif

  ! Inflate zero layers
  correction = 0.0
  do k = 1,nk
    if ( h(k) <= min_thickness ) then
      delta = min_thickness - h(k)
      correction = correction + delta
      h(k) = h(k) + delta
    endif
  enddo

  ! Modify thicknesses of nonzero layers to ensure volume conservation
  maxThickness = h(1)
  k_found = 1
  do k = 1,nk
    if ( h(k) > maxThickness ) then
      maxThickness = h(k)
      k_found = k
    endif
  enddo

  h(k_found) = h(k_found) - correction

end subroutine old_inflate_layers_1d

!> Inflate vanished layers to finite (nonzero) width for a block of columns, as in old_inflate_layers_1d
subroutine old_inflate_layers_block(nib, njb, iie, jje, do_ij, min_thickness, nk, h)
  integer, intent(in)    :: nib  !< The first dimension of the block arrays
  integer, intent(in)    :: njb  !< The second dimension of the block arrays
  integer, intent(in)    :: iie  !< The number of columns of this block in the first dimension
  integer, intent(in)    :: jje  !< The number of columns of this block in the second dimension
  logical, intent(in)    :: do_ij(nib,njb) !< True for the columns to work on
  real,    intent(in)    :: min_thickness  !< Minimum allowed thickness [H ~> m or kg m-2] or other units
  integer, intent(in)    :: nk             !< Number of layers in the grid
  real,    intent(inout) :: h(nib,njb,nk)  !< Layer thicknesses [H ~> m or kg m-2] or other units

  ! Local variables
  integer :: k_found(nib,njb)
  integer :: count_nonzero_layers(nib,njb)
  logical :: do_inflate(nib,njb)    ! True for the columns with some, but not all, layers vanished
  real    :: delta         ! An increase to a layer to increase it to the minimum thickness in the
                           ! same units as h, often [H ~> m or kg m-2]
  real    :: h_k           ! The thickness of a layer in the same units as h, often [H ~> m or kg m-2]
  integer :: n_add         ! 1 if a layer has not vanished, or 0 otherwise
  integer :: k_new         ! The index of a layer that is thicker than those above it, or 0
  real    :: correction(nib,njb) ! The accumulated correction that will be applied to the thickest layer
                           ! to give mass conservation in the same units as h, often [H ~> m or kg m-2]
  real    :: maxThickness(nib,njb) ! The thickness of the thickest layer in the same units as h,
                           ! often [H ~> m or kg m-2]
  integer :: ii, jj, k

  !$omp target enter data map(alloc: k_found, count_nonzero_layers, do_inflate, correction, maxThickness)

  ! The loops below store into every column, because masked stores are slow on some CPUs.  The columns
  ! that are not worked on get thicknesses of 0.

  ! Count number of nonzero layers
  do concurrent (jj=1:jje)
    do concurrent (ii=1:iie)
      count_nonzero_layers(ii,jj) = 0
    enddo
    do k = 1,nk
      do concurrent (ii=1:iie) DO_LOCALITY(local(n_add))
        n_add = 0
        if (do_ij(ii,jj)) then ; if ( h(ii,jj,k) > min_thickness ) n_add = 1 ; endif
        count_nonzero_layers(ii,jj) = count_nonzero_layers(ii,jj) + n_add
      enddo
    enddo
  enddo

  ! Columns with all layer thicknesses greater than the threshold are left alone, and if all
  ! thicknesses are zero, they are all inflated.
  do concurrent (jj=1:jje, ii=1:iie)
    do_inflate(ii,jj) = do_ij(ii,jj) .and. (count_nonzero_layers(ii,jj) /= nk) .and. &
                        (count_nonzero_layers(ii,jj) /= 0)
    correction(ii,jj) = 0.0
    k_found(ii,jj) = 1
  enddo

  ! Inflate zero layers
  do concurrent (jj=1:jje)
    do k = 1,nk
      do concurrent (ii=1:iie) DO_LOCALITY(local(delta, h_k))
        h_k = 0.0 ; if (do_ij(ii,jj)) h_k = h(ii,jj,k)
        delta = 0.0 ; if (do_inflate(ii,jj) .and. (h_k <= min_thickness)) delta = min_thickness - h_k
        correction(ii,jj) = correction(ii,jj) + delta
        h_k = h_k + delta
        if (do_ij(ii,jj) .and. (count_nonzero_layers(ii,jj) == 0)) h_k = min_thickness
        h(ii,jj,k) = h_k
      enddo
    enddo

    ! Modify thicknesses of nonzero layers to ensure volume conservation
    do concurrent (ii=1:iie)
      maxThickness(ii,jj) = h(ii,jj,1)
    enddo
    do k = 1,nk
      do concurrent (ii=1:iie) DO_LOCALITY(local(k_new))
        ! k_found only increases, so using max here is the same as setting it to k where h is larger.
        k_new = 0 ; if ( h(ii,jj,k) > maxThickness(ii,jj) ) k_new = k
        k_found(ii,jj) = max(k_found(ii,jj), k_new)
        maxThickness(ii,jj) = max(maxThickness(ii,jj), h(ii,jj,k))
      enddo
    enddo

    do concurrent (ii=1:iie, do_inflate(ii,jj))
      h(ii,jj,k_found(ii,jj)) = h(ii,jj,k_found(ii,jj)) - correction(ii,jj)
    enddo
  enddo

  !$omp target exit data map(release: k_found, count_nonzero_layers, do_inflate, correction, maxThickness)

end subroutine old_inflate_layers_block

end module coord_rho
