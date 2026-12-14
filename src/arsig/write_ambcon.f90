!
!! write_ambcon.f90
!!
!!    Copyright (C) 2018 by Wuhan University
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
!! Contributor: Maorong Ge, Jianghui Geng, Songfeng Yang
!! 
!!
!!
!! purpose  : write ambiguity constraint
!! parameter:
!!    input : indp -- # of independent SD ambiguities
!!            SD   -- single-difference ambiguities
!!            ACF  -- fractional part of initial phases
!!            AS   -- ambiguity station
!!    output:
!
subroutine write_ambcon(indp, SD, ACF, AS)
  implicit none
  include '../header/const.h'
  include 'ambssd.h'
  include 'arscfg.h'
  include 'ambsit.h'

  integer*4 idxfrq(MAXSYS, 2)
  common idxfrq

  integer*4 indp
  type(arscfg) ACF
  type(ambsit) AS
  type(ambssd) SD(1:*)
!
!! local
  integer*4 i, j, lfn, arc, i0, wl, nl
  real*8 datum_end(AS%now), end_time, f1, f2
  real*8, parameter :: no_datum = huge(0.d0)
  type(ambssd) XSD
  character*3 prn
!
!! function used
  integer*4 get_valid_unit
!
!! re-arrange SD
  do i = 1, indp - 1
    do j = i + 1, indp
      if (SD(i)%iepc(2) .gt. SD(j)%iepc(2)) then
        XSD = SD(i)
        SD(i) = SD(j)
        SD(j) = XSD
      endif
    enddo
  enddo
!
!! write constraint header
  lfn = get_valid_unit(10)
  open (lfn, file=ACF%flncon, status='replace')
  write (lfn, '(a38,2x,a4,16x,a)') 'SD and Undifferenced Datum Constraints', AS%name, 'COMMENT'
  write (lfn, '(4x,a2,54x,a)') 'UD', 'TYPE OF CONSTRAINT'
  if(ACF%ntot_G.gt.0) write (lfn, '(3i6,42x,a)') ACF%ntot_G,ACF%nwlfx_G,ACF%nwnfx_G,'G   AMB FIXING (T/W/N)'
  if(ACF%ntot_E.gt.0) write (lfn, '(3i6,42x,a)') ACF%ntot_E,ACF%nwlfx_E,ACF%nwnfx_E,'E   AMB FIXING (T/W/N)'
  if(ACF%ntot_C.gt.0) write (lfn, '(3i6,42x,a)') ACF%ntot_C,ACF%nwlfx_C,ACF%nwnfx_C,'C2  AMB FIXING (T/W/N)'
  if(ACF%ntot_3.gt.0) write (lfn, '(3i6,42x,a)') ACF%ntot_3,ACF%nwlfx_3,ACF%nwnfx_3,'C3  AMB FIXING (T/W/N)'
  if(ACF%ntot_J.gt.0) write (lfn, '(3i6,42x,a)') ACF%ntot_J,ACF%nwlfx_J,ACF%nwnfx_J,'J   AMB FIXING (T/W/N)'
  if(ACF%lsearch) then
    write (lfn, '(3i6,4x,a8,30x,a)') ACF%ntot_ind,ACF%nwl_ind,ACF%nwn_ind,'LAMBDA  ','IND AMB FIXING (T/W/N)'
    if(ACF%features(1) .gt. 1.1) then
        write(lfn,'(i12, 3f12.4,12x,a)') nint(ACF%features(1)), (ACF%features(i), i=2,4), 'NCAD DISMIN RATIO PENAL'
        write(lfn,'(4f12.4,12x,a)')      (ACF%features(i), i=5,8), 'ADOP WRATIO PRATIO NOBS'
    endif
  else
    write (lfn, '(3i6,4x,a8,30x,a)') ACF%ntot_ind,ACF%nwl_ind,ACF%nwn_ind,'ROUNDING','IND AMB FIXING (T/W/N)'
  endif

  if(indp .ne. 0) then
     write (lfn, '(4x, a6,50x,a)') 'SUCESS','AR RESULT'
  else
     write (lfn, '(4x, a6,50x,a)') 'FAIL  ','AR RESULT'
  endif

  write (lfn, '(60x,a)') 'END OF HEADER'
!
!! Merge datum records with the SD records in order of ending epoch.
  datum_end = no_datum
  if (indp .gt. 0) call select_datums()
  arc = minloc(datum_end, dim=1, mask=datum_end .lt. no_datum)
  do i = 1, indp + 1
    end_time = no_datum
    if (i .le. indp) end_time = ACF%dintv*(SD(i)%iepc(2) - 1)
    do while (arc .ne. 0)
      if (datum_end(arc) .gt. end_time + 0.5d-6) exit
      prn = ACF%prn(AS%isat(arc))
      i0 = index(GNSS_PRIO, prn(1:1))
      f1 = FREQ_SYS(idxfrq(i0, 1), i0)
      f2 = FREQ_SYS(idxfrq(i0, 2), i0)
      wl = nint(AS%xrwl(arc))
      nl = nint((f1 + f2)/f1*AS%xamb(arc) - f2/(f1 - f2)*wl)
      call write_constraint('U', prn, '   ', AS%iepc(:, arc), wl, nl, AS%span_time(:, AS%span_id(arc)))
      datum_end(arc) = no_datum
      arc = minloc(datum_end, dim=1, mask=datum_end .lt. no_datum)
    end do
    if (i .le. indp) then
      call write_constraint(' ', ACF%prn(SD(i)%ipt(1)), ACF%prn(SD(i)%ipt(2)), SD(i)%iepc, &
        nint(SD(i)%rwl), nint(SD(i)%rnl))
    end if
  enddo
  close (lfn)

contains

  subroutine select_datums()
    character*6, parameter :: clock_systems = 'GREC3J'
    character*1 sys, refsys, span_sys
    integer*4 eligible(AS%nspan), by_start(AS%nspan), duration(AS%now)
    integer*4 edge, endpoint, node, system, best, k, span_id
    integer*4 step, pos, saved
    real*8 coverage_end

    eligible = 0
    duration = AS%iepc(2, 1:AS%now) - AS%iepc(1, 1:AS%now)
    do edge = 1, indp
      do endpoint = 1, 2
        node = SD(edge)%arc(endpoint)
        span_id = AS%span_id(node)
        if (span_id .ne. 0) eligible(span_id) = node
      end do
    end do

    ! Sort spans by their original start times without rounding to epochs.
    by_start = [(k, k=1, AS%nspan)]
    step = AS%nspan/2
    do while (step .gt. 0)
      do k = step + 1, AS%nspan
        saved = by_start(k)
        pos = k
        do while (pos .gt. step)
          if (AS%span_time(1, by_start(pos - step)) .le. AS%span_time(1, saved)) exit
          by_start(pos) = by_start(pos - step)
          pos = pos - step
        end do
        by_start(pos) = saved
      end do
      step = step/2
    end do

    ! The float solve knows which clock the ISB systems actually share.
    refsys = AS%rckrefsys
    if (index(clock_systems, refsys) .eq. 0 .or. index(ACF%isbsys, refsys) .ne. 0) then
      ! Legacy float files can only infer the reference from the observed spans.
      refsys = ' '
      do system = 1, len(clock_systems)
        sys = clock_systems(system:system)
        if (index(ACF%isbsys, sys) .ne. 0) cycle
        if (.not. any(AS%span_sys(1:AS%nspan) .eq. sys)) cycle
        refsys = sys
        exit
      end do
    end if

    do system = 1, len(clock_systems)
      sys = clock_systems(system:system)
      if (sys .eq. 'R' .or. index(ACF%isbsys, sys) .ne. 0) cycle
      coverage_end = 0.d0
      best = 0
      do k = 1, AS%nspan
        span_id = by_start(k)
        span_sys = AS%span_sys(span_id)
        if (span_sys .ne. sys) then
          if (sys .ne. refsys .or. index(ACF%isbsys, span_sys) .eq. 0) cycle
        end if

        ! Adjacent WNO epochs do not share a clock state. A random-walk
        ! clock carries information across non-overlapping spans.
        if (ACF%rckmod(1:3) .eq. 'WNO' .and. &
            (AS%span_time(1, span_id) - coverage_end)*86400.d0 .gt. MAXWND) then
          if (best .ne. 0) datum_end(best) = span_end_seconds(AS%span_id(best))
          best = 0
        end if
        coverage_end = max(coverage_end, AS%span_time(2, span_id))

        node = eligible(span_id)
        if (node .eq. 0 .or. span_sys .ne. sys) cycle
        if (best .eq. 0) then
          best = node
        else if (duration(node) .gt. duration(best)) then
          best = node
        else if (duration(node) .eq. duration(best)) then
          best = min(best, node)
        end if
      end do
      if (best .ne. 0) datum_end(best) = span_end_seconds(AS%span_id(best))
    end do
  end subroutine

  real*8 function span_end_seconds(span_id)
    integer*4, intent(in) :: span_id

    real*8 ptime

    ptime = AS%span_time(2, span_id)
    span_end_seconds = (int(ptime) - ACF%jd0)*86400.d0 + span_sod(ptime) - ACF%sod0
  end function

  real*8 function span_sod(ptime)
    real*8, intent(in) :: ptime

    ! The text ambiguity file rounds MJD to 10 decimal places. Round the
    ! sub-day time at comparable precision before serializing it.
    span_sod = anint((ptime - int(ptime))*86400.d0*1.d5)/1.d5
  end function

  subroutine write_constraint(tag, first, second, epochs, wide_lane, narrow_lane, ptime)
    character*1, intent(in) :: tag
    character*3, intent(in) :: first, second
    integer*4, intent(in) :: epochs(2), wide_lane, narrow_lane
    real*8, optional, intent(in) :: ptime(2)
    integer*4 k, jd, iy(2), imon(2), id(2), ih(2), im(2)
    real*8 is(2), sod

    do k = 1, 2
      if (present(ptime)) then
        call timinc(int(ptime(k)), 0.d0, span_sod(ptime(k)), jd, sod)
      else
        call timinc(ACF%jd0, ACF%sod0, ACF%dintv*(epochs(k) - 1), jd, sod)
      end if
      call mjd2date(jd, sod, iy(k), imon(k), id(k), ih(k), im(k), is(k))
    end do
    write (lfn, '(a1,2(a3,1x),2(i4,4i3,f10.6,1x),2i13)') tag, first, second, &
      iy(1), imon(1), id(1), ih(1), im(1), is(1), iy(2), imon(2), id(2), ih(2), im(2), is(2), wide_lane, narrow_lane
  end subroutine
end
