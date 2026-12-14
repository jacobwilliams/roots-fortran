!*****************************************************************************************
!>
!  Test of the `iflag = -2` (max iterations reached) handling.
!
!  For the methods tested, every iteration after the two endpoint evaluations
!  evaluates `f` exactly once. So if an unlimited run needs `k` iterations
!  (its evaluation count minus 2), then a run limited to:
!
!   * `maxiter = k`   must converge (`iflag = 0`) with the same `xzero` and `fzero`.
!   * `maxiter = k-1` must stop with `iflag = -2`.
!
!  The first check catches a converged run reported as failed, the second
!  a run that ran out of iterations reported as converged.

program test_maxiter_flag

use root_module, only: wp => root_module_rk, root_scalar
implicit none

abstract interface
    function fun(x) result(y)
        import :: wp
        real(wp), intent(in) :: x
        real(wp) :: y
    end function
end interface

type :: test_case
    procedure(fun), pointer, nopass :: f => null()  !! function to find the root of
    real(wp) :: ax = 0.0_wp                         !! bracket [ax, bx]
    real(wp) :: bx = 0.0_wp
    character(len=20) :: name = ''                  !! for messages
end type

character(len=*), parameter :: methods(*) = [character(len=12) :: &
    'brent', 'brentq', 'brenth', 'chandrupatla', 'toms748']

integer, parameter :: ntest = 6
real(wp), parameter :: ax(ntest) = [0.0_wp, 2.0_wp, 0.0_wp, -1.0_wp, 0.0_wp, 0.0_wp]
real(wp), parameter :: bx(ntest) = [1.0_wp, 3.0_wp, 2.0_wp,  1.0_wp, 1.0_wp, 1.0_wp]

real(wp), parameter :: rtol(*) = [1.0e-13_wp, 1.0e-6_wp]
real(wp), parameter :: ftol(*) = [0.0_wp, 1.0e-8_wp]

integer,parameter :: maxiter_unlimited = 10000

type(test_case), allocatable :: cases(:)
procedure(fun), pointer :: current_f => null() ! the function wrapped by f below
integer :: nevals ! evaluation counter, updated by f below

integer :: im, ic, itol
integer :: nfail, ncheck

cases = [ test_case(f1,  0.0_wp, 1.0_wp, 'cos(x)-x'),          &
          test_case(f2,  2.0_wp, 3.0_wp, 'x^3-2x-5'),          &
          test_case(f3,  0.0_wp, 2.0_wp, 'exp(x)-2'),          &
          test_case(f4, -1.0_wp, 1.0_wp, 'tanh(20(x-0.3))'),   &
          test_case(f5,  0.0_wp, 1.0_wp, '(x-0.7)^3'),         &
          test_case(f6,  0.0_wp, 1.0_wp, 'x*exp(-x)-0.1') ]

nfail  = 0
ncheck = 0

do im = 1, size(methods)
    do ic = 1, size(cases)
        do itol = 1, size(rtol)
            call check_case( &
                method=trim(methods(im)), &
                tc=cases(ic), &
                ftol=ftol(itol), rtol=rtol(itol))
        end do
    end do
end do

write(*,'(I0,A,I0,A)') nfail, ' failures in ', ncheck, ' checks'
if (nfail > 0) error stop 'test_maxiter_flag failed'

contains

    subroutine check_case(method, tc, ftol, rtol)
        !! Compare runs with maxiter = 1, 2, ... against an unlimited run.
        character(len=*), intent(in) :: method
        type(test_case), intent(in) :: tc
        real(wp), intent(in) :: ftol, rtol

        character(len=*), parameter :: fmt = &
            '("FAIL ",A," ",A," rtol=",ES8.1," maxiter=",I0," iflag=",I0,": ",A)'

        real(wp) :: xref, fref   ! result of the unlimited run
        integer  :: nref         ! evaluations used by the unlimited run
        integer  :: iflag, m

        current_f => tc%f
        nevals = 0
        call root_scalar(method, f, tc%ax, tc%bx, xref, fref, iflag, &
                         ftol=ftol, rtol=rtol, maxiter=maxiter_unlimited)
        nref = nevals
        if (iflag /= 0) then
            write(*,fmt) method, trim(tc%name), rtol, maxiter_unlimited, iflag, &
                         'unlimited run failed'
            nfail = nfail + 1
            return
        end if

        ! every iteration evaluates f at least once, so m <= nref suffices
        do m = 1, nref
            block
                real(wp) :: xzero, fzero
                nevals = 0
                call root_scalar(method, f, tc%ax, tc%bx, xzero, fzero, iflag, &
                                 ftol=ftol, rtol=rtol, maxiter=m)
                ncheck = ncheck + 1

                if (nevals < nref) then
                    ! cut short: must report max iterations reached
                    if (iflag /= -2) then
                        write(*,fmt) method, trim(tc%name), rtol, m, iflag, &
                                     'stopped early but iflag /= -2'
                        nfail = nfail + 1
                    end if
                else
                    ! did the same amount of work as the unlimited run
                    ! the result should match the reference
                    if (iflag /= 0 .or. xzero /= xref .or. fzero /= fref) then
                        write(*,fmt) method, trim(tc%name), rtol, m, iflag, &
                                     'should equal the unlimited run'
                        nfail = nfail + 1
                    end if
                    exit
                end if
            end block
        end do

    end subroutine check_case

    subroutine fail(method, tc, rtol, m, iflag, msg)
        character(len=*), intent(in) :: method, msg
        type(test_case), intent(in) :: tc
        real(wp), intent(in) :: rtol
        integer, intent(in) :: m, iflag
        write(*,'(A,1X,A,1X,A,A,ES8.1,A,I0,A,I0,2A)') 'FAIL', method, trim(tc%name), &
            ' rtol=', rtol, ' maxiter=', m, ' iflag=', iflag, ': ', msg
        nfail = nfail + 1
    end subroutine fail

    ! Wrapper function which counts evaluations
    function f(x) result(y)
        real(wp), intent(in) :: x
        real(wp) :: y
        nevals = nevals + 1
        y = current_f(x)
    end function

    function f1(x) result(y)
        real(wp), intent(in) :: x
        real(wp) :: y
        y = cos(x) - x
    end function

    function f2(x) result(y)
        real(wp), intent(in) :: x
        real(wp) :: y
        y = x**3 - 2.0_wp*x - 5.0_wp
    end function

    function f3(x) result(y)
        real(wp), intent(in) :: x
        real(wp) :: y
        y = exp(x) - 2.0_wp
    end function

    function f4(x) result(y)
        real(wp), intent(in) :: x
        real(wp) :: y
        y = tanh(20.0_wp*(x - 0.3_wp))     ! steep, flat away from the root
    end function

    function f5(x) result(y)
        real(wp), intent(in) :: x
        real(wp) :: y
        y = (x - 0.7_wp)**3                ! triple root: slow convergence
    end function

    function f6(x) result(y)
        real(wp), intent(in) :: x
        real(wp) :: y
        y = x*exp(-x) - 0.1_wp
    end function

end program test_maxiter_flag
!*****************************************************************************************
