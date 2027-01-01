#!/usr/bin/env bash
# Offline regression for GLONASS frequency assignment inside a day.
set -eu
src="$(cd "$(dirname "$0")/../src" && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"
cat > check.f90 <<'F90'
program check
  implicit none
  include 'const.h'
  integer :: mjd, modified_julday, channels(MAXSAT_R), flags(5,MAXSAT_R), set_flag
  logical*1 :: istrue
  real(8) :: epochs(5) = [0.d0,120.d0,150.d0,160.d0,180.d0]
  open(10,file='sat_parameters',status='new')
  write(10,'(a)') '+prn_indexed'
  call row('R06','R733',   0, 120,-4)
  call row('R06','R803', 150, 300,-6)
  call row('R26','R803',   0, 125,-6)
  call row('R26','R733', 160, 300,-4)
  write(10,'(a)') '-prn_indexed'
  close(10)
  mjd=modified_julday(21,0,2025)
  call expect(  0.d0,  -4,-6)
  call expect(120.d0,  -4,-6)
  call expect(120.1d0,  0,-6)
  call expect(149.9d0,  0, 0)
  call expect(150.d0,  -6, 0)
  call expect(160.d0,  -6,-4)
  call expect(120.d0,  -4,-6)  ! An earlier query must not reuse a later assignment.
  flags=0
  flags(3,6)=set_flag(0,'lowele')  ! First sample on the new carrier is unusable.
  call mark_glonass_arcs(5,mjd,epochs,flags)
  if (.not.istrue(flags(4,6),'gap') .or. .not.istrue(flags(4,26),'gap')) error stop 'missed new arc'
  if (any(flags([1,2,5],6)/=0) .or. .not.istrue(flags(3,6),'lowele')) error stop 'unexpected flags'
contains
  subroutine row(prn,svn,first,last,k)
    character(*) :: prn,svn
    integer :: first,last,k
    write(10,'(1x,a3,2x,a4,2x,2("2025021:",i5.5,1x),27x,i3)') prn,svn,first,last,k
  end subroutine

  subroutine expect(t,a,b)
    real(8) :: t
    integer :: a,b
    call read_glschn(mjd,t,channels)
    if (channels(6)/=a .or. channels(26)/=b) error stop 'unexpected slot-channel assignment'
  end subroutine
end program
F90
"${FC:-gfortran}" -I"$src/header" -o check check.f90 \
    "$src/lib/read_glschn.f90" "$src/lib/get_valid_unit.f90" "$src/lib/modified_julday.f90" \
    "$src/tedit/mark_glonass_arcs.f90" "$src/tedit/istrue.f90" "$src/tedit/set_flag.f90"
./check
