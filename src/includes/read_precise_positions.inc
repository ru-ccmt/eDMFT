  ! Called immediately after the last symmetry record in case.struct.
  ! Each row belongs to a physical site, including equivalent atoms.
  subroutine read_precise_positions(unit, coordinates)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: error_unit
    implicit none
    integer, intent(in) :: unit
    real(8), intent(inout) :: coordinates(:,:)
    character(256) :: row
    real(8) :: xyz(3), delta(3)
    integer :: site, status

    read(unit,'(a)',iostat=status) row
    if (is_iostat_end(status)) return
    if (status /= 0) error stop 'Unable to read the optional structure footer'
    if (trim(row) /= 'Precise positions') return

    do site = 1, size(coordinates, 2)
       ! Read exactly one line per site. A list-directed read from the unit
       ! could otherwise borrow a missing component from the following site.
       read(unit,'(a)',iostat=status) row
       if (status == 0) then
          xyz = ieee_value(0.0d0, ieee_quiet_nan)
          read(row,*,iostat=status) xyz
       endif
       if (status /= 0) then
          write(error_unit,*) 'Invalid Precise positions record for site', site
          error stop 1
       endif
       if (.not.all(ieee_is_finite(xyz))) error stop 'Nonfinite Precise positions record'
       delta = xyz - coordinates(:,site)
       if (maxval(abs(delta-anint(delta))) > 1.d-8) then
          write(error_unit,*) 'Inconsistent site and Precise positions records at site', site
          error stop 1
       endif
       coordinates(:,site) = xyz
    enddo
  end subroutine read_precise_positions
