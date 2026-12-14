!
!! save_amb_span.f90
!!
!!    Copyright (C) 2023 by Wuhan University
!!
!!    This program belongs to PRIDE PPP-AR which is an open source software:
!!    you can redistribute it and/or modify it under the terms of the GNU
!!    General Public License (version 3) as published by the Free Software Foundation.
!!
!!    This program is distributed in the hope that it will be useful,
!!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!!    GNU General Public License (version 3) for more details.
!!
!!    You should have received a copy of the GNU General Public License
!!    along with this program. If not, see <https://www.gnu.org/licenses/>.
!!
!! Contributor: Bingchen Fu
!!
!! purpose  : record observed one-way ambiguity spans before fixing filters
!!            so float arcs contribute to receiver-clock coverage
!! parameter:
!!    input : ACF     -- ambiguity fixing configuration and session start
!!            prn     -- satellite identifier
!!            ptime   -- first and last observation times of the arc (MJD)
!!    in/out: AS      -- station ambiguity data and saved arc spans
!!    output: span_id -- saved span index, or zero if the span was not saved
!
subroutine save_amb_span(ACF, AS, prn, ptime, span_id)
  implicit none
  include '../header/const.h'
  include 'arscfg.h'
  include 'ambsit.h'

  type(arscfg), intent(in) :: ACF
  type(ambsit), intent(inout) :: AS
  character*3, intent(in) :: prn
  real*8, intent(in) :: ptime(2)
  integer*4, intent(out) :: span_id

  character*1 sys
  integer*4 prn_number, ierr, bds_system_class

  span_id = 0
  if (.not. (ptime(1) .gt. 0.d0 .and. ptime(2) .ge. ptime(1))) return
  sys = prn(1:1)
  if (index(GNSS_PRIO, sys) .eq. 0) return
  if (sys .eq. 'C') then
    read (prn(2:3), '(i2)', iostat=ierr) prn_number
    if (ierr .ne. 0) return
    if (bds_system_class(prn_number, ACF%jd0, nint(ACF%sod0)) .eq. 3) sys = '3'
  end if

  if (AS%nspan .ge. size(AS%span_sys)) then
    write (*, '(a)') '***ERROR(save_amb_span): too many observation spans'
    call exit(1)
  end if
  AS%nspan = AS%nspan + 1
  span_id = AS%nspan
  AS%span_time(:, span_id) = ptime
  AS%span_sys(span_id) = sys
end subroutine
