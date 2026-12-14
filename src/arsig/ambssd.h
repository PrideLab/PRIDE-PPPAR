!
!! DIFferential AMBiguity
type ambssd
  integer*4 id,ig,iv,iepc(2),ipt(2)
  integer*4 arc(2)  ! original indices in the station's one-way ambiguity array
  real*8 elv,rwl,swl,rnl,snl,dec
  character*1 sys
end type
