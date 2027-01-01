! A phase ambiguity cannot span different FDMA carriers, even if the same slot
! stays visible. Mark the first surviving observation, after residual editing.
subroutine mark_glonass_arcs(nepo, mjd, ti, flag)
  implicit none
  include '../header/const.h'
  integer*4 nepo, mjd, flag(nepo, MAXSAT_R)
  real*8 ti(nepo)
  integer*4 iepo, slot, channel(MAXSAT_R), previous(MAXSAT_R), set_flag
  logical*1 seen(MAXSAT_R), istrue

  seen = .false.
  do iepo = 1, nepo
    call read_glschn(mjd, ti(iepo), channel)
    do slot = 1, MAXSAT_R
      if (.not. istrue(flag(iepo, slot), 'ok')) cycle
      if (seen(slot)) then
        if (previous(slot) .ne. channel(slot)) flag(iepo, slot) = set_flag(flag(iepo, slot), 'gap')
      endif
      previous(slot) = channel(slot)
      seen(slot) = .true.
    enddo
  enddo
end subroutine
