!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! ALPS Project: Algorithms and Libraries for Physics Simulations
!
! ALPS Libraries
!
! Copyright (C) 2011 by Synge Todo <wistaria@comp-phys.org>
!
! ALPS Project: https://alps.comp-phys.org/
! SPDX-License-Identifier: MIT
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! オリジナルコード：宮下精二著「熱・統計力学」(培風館 1993年) p.263

module ising_mod
  use, intrinsic :: iso_c_binding, only: c_short, c_double
  implicit none

  ! Random numbers in [0,1) from the C library. The 48 bits of XSEED are the
  ! state of the generator: each thread has its own, and checkpoints keep it.
  interface
     function erand48(xsubi) bind(C, name="erand48")
       import :: c_short, c_double
       integer(c_short), intent(inout) :: xsubi(3)
       real(c_double) :: erand48
     end function erand48
  end interface

  integer(c_short) :: XSEED(3)
  integer, allocatable, dimension(:) :: IP, IM
  integer, allocatable, dimension(:,:) :: IS
  real*8, allocatable, dimension(:) :: P
  integer :: K, MCS, INT, L
  real :: TEMP
  !$omp threadprivate (K, MCS, INT, TEMP, IP, IM, P, IS, XSEED, L)
end module ising_mod

! subroutine alps_init
subroutine alps_init(caller)
  use ising_mod
  implicit none
  include "alps/fortran/alps_fortran.h"
  integer :: caller(2)
  integer :: i, j
  integer :: BITS(3)
  real*8 :: W, SEED

  call alps_get_parameter(TEMP, "TEMPERATURE", ALPS_REAL, caller)
  call alps_get_parameter(L, "L", ALPS_INT, caller)
  call alps_get_parameter(MCS, "MCS", ALPS_INT, caller)
  call alps_get_parameter(INT, "INT", ALPS_INT, caller)
  ! ALPS gives each run its own seed below 2**32, too large for an integer
  call alps_get_parameter(SEED, "WORKER_SEED", ALPS_DOUBLE_PRECISION, caller)

  write(0, *) "----- alps_init -----"
  write(0, *) "   TEMP = ", TEMP
  write(0, *) "   MCS = ", MCS
  write(0, *) "   INT = ", INT
  write(0, *) "   L = ", L
  write(0, *) "   SEED = ", SEED

  allocate( IP(L) )
  allocate( IM(L) )
  allocate( P(-4:4) )
  allocate( IS(L, L) )

  K = 0

  ! the state that srand48(SEED) sets: three numbers of 16 bits, stored as signed
  BITS(1) = 13070
  BITS(2) = mod(SEED, 65536.D0)
  BITS(3) = SEED / 65536.D0
  where (BITS > 32767) BITS = BITS - 65536
  XSEED = BITS

  do i = -4, 4
     W = exp(float(i)/TEMP)
     P(i) = W / (W + 1/W)
  end do

  do i = 1, L
     IP(i) = i + 1
     IM(i) = i - 1
  end do

  do i = 1, L
     do j = 1, L
        IS(i, j) = 1
     end do
  end do

  IP(L) = 1
  IM(1) = L

  return
end subroutine alps_init

! subroutine alps_run
subroutine alps_run(caller)
  use ising_mod
  implicit none
  include "alps/fortran/alps_fortran.h"
  integer :: caller(2)
  integer :: i, j, M
  real*8 :: EN, MG

  do i = 1, L
     do j = 1, L
        M = IS(IP(i), j) + IS(i, IP(j)) + IS(IM(i), j) + IS(i, IM(j))
        IS(i, j) = -1

        if(P(M).gt.erand48(XSEED)) IS(i, j) = 1
     end do
  end do

  ! EN is the sum of s_i * s_j over the bonds: minus the energy for J = 1
  EN = 0.0D0
  MG = 0.0D0
  do i = 1, L
     do j = 1, L
        EN = EN + IS(i, j) * (IS(IP(i), j) + IS(i, IP(j)))
        MG = MG + IS(i, j)
     end do
  end do

 call alps_accumulate_observable(EN, 1, ALPS_DOUBLE_PRECISION, "Energy", caller)
 call alps_accumulate_observable(MG, 1, ALPS_DOUBLE_PRECISION, "Magnetization", caller)
  K = K + 1

  return
end subroutine alps_run

! alps_init_observables
subroutine alps_init_observables(caller)
  implicit none
  include "alps/fortran/alps_fortran.h"
  integer :: caller(2)

  call alps_init_observable(1, ALPS_REAL, "Energy", caller)
  call alps_init_observable(1, ALPS_REAL, "Magnetization", caller)

  return
end subroutine alps_init_observables

! alps_progerss
subroutine alps_progress(prgrs, caller)
  use ising_mod
  implicit none
  include "alps/fortran/alps_fortran.h"
  integer :: caller(2)
  real*8 :: prgrs

  prgrs = K / (INT + MCS)

end subroutine alps_progress

! alps_is_thermalized
subroutine alps_is_thermalized(thrmlz, caller)
  use ising_mod
  implicit none
  include "alps/fortran/alps_fortran.h"
  integer :: caller(2)
  integer :: thrmlz

  if(K >= INT) then
     thrmlz = 1
  else
     thrmlz = 0
  end if

  return
end subroutine alps_is_thermalized

! alps_save
subroutine alps_save(caller)
  use ising_mod
  implicit none
  include "alps/fortran/alps_fortran.h"
  integer caller(2)
  integer :: BITS(3)

  call alps_dump(K, 1, ALPS_INT, caller)
  BITS = XSEED
  call alps_dump(BITS, 3, ALPS_INT, caller)
  call alps_dump(IS, L * L, ALPS_INT, caller)

  return
end subroutine alps_save

! alps_load
subroutine alps_load(caller)
  use ising_mod
  implicit none
  include "alps/fortran/alps_fortran.h"
  integer :: caller(2)
  integer :: BITS(3)

  call alps_restore(K, 1, ALPS_INT, caller)
  call alps_restore(BITS, 3, ALPS_INT, caller)
  XSEED = BITS
  call alps_restore(IS, L * L, ALPS_INT, caller)

  return
end subroutine alps_load

! alps_finalize
subroutine alps_finalize(caller)
  use ising_mod
  implicit none
  include "alps/fortran/alps_fortran.h"
  integer :: caller(2)

  deallocate(IP)
  deallocate(IM)
  deallocate(P)
  deallocate(IS)

  return
end subroutine alps_finalize

