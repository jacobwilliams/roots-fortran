! Regression for rejecting non-bracketing endpoint values without multiplying
! them (which may overflow or underflow).
program root_bracket_sign
    use root_module, only: wp => root_module_rk, root_scalar
    use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_set_flag, &
                                             ieee_overflow, ieee_underflow
    implicit none

    real(wp) :: values(6), value, a, b, xzero, fzero
    real(wp), parameter :: tol = 10.0_wp * epsilon(1.0_wp)
    integer :: i, j, k, iflag, nfailed, ncheck
    logical :: bisect_used, overflowed, underflowed

    nfailed = 0
    ncheck = 0
    values = [tiny(1.0_wp), -tiny(1.0_wp), huge(1.0_wp)/4.0_wp, &
              -huge(1.0_wp)/4.0_wp, 1.0_wp, -1.0_wp]

    ! Positive and negative constants have no root on either ordering of
    ! the bracket. Check both callback and precomputed endpoint paths.
    do i = 1, size(values)
        value = values(i)
        do j = 1, 2
            a = real(j-1,wp)
            b = 1.0_wp - a
            do k = 1, 2
                call ieee_set_flag(ieee_overflow, .false.)
                call ieee_set_flag(ieee_underflow, .false.)
                bisect_used = .true.
                if (k == 1) then
                    call root_scalar('bisection', constant, a, b, xzero, fzero, iflag, &
                                     ftol=0.0_wp, atol=tol, maxiter=100, &
                                     bisect_on_failure=.true., bisect_used=bisect_used)
                else
                    call root_scalar('bisection', constant, a, b, xzero, fzero, iflag, &
                                     ftol=0.0_wp, atol=tol, maxiter=100, fax=value, fbx=value, &
                                     bisect_on_failure=.true., bisect_used=bisect_used)
                end if
                call ieee_get_flag(ieee_overflow, overflowed)
                call ieee_get_flag(ieee_underflow, underflowed)
                call check(iflag == -1 .and. xzero == a .and. fzero == value .and. &
                           .not. bisect_used, 'invalid bracket')
                call check(.not. overflowed .and. .not. underflowed, 'no product range exception')
            end do
        end do
    end do

    ! Ordinary and small valid brackets have identical endpoint and root
    ! semantics. In particular, an exact endpoint zero must be accepted.
    do j = 1, 2
        a = real(j-1,wp)
        b = 1.0_wp - a
        call root_scalar('bisection', small_linear, a, b, xzero, fzero, iflag, &
                         ftol=0.0_wp, atol=tol, maxiter=100)
        call check(iflag == 0 .and. abs(xzero-0.5_wp) <= tol .and. fzero == 0.0_wp, &
                   'small valid bracket')
        call root_scalar('bisection', linear, a, b, xzero, fzero, iflag, &
                         ftol=0.0_wp, atol=tol, maxiter=100)
        call check(iflag == 0 .and. abs(xzero-0.5_wp) <= tol .and. fzero == 0.0_wp, &
                   'ordinary valid bracket')
        call root_scalar('bisection', endpoint, a, b, xzero, fzero, iflag, &
                         ftol=0.0_wp, atol=tol, maxiter=100)
        call check(iflag == 0 .and. xzero == 0.0_wp .and. fzero == 0.0_wp, &
                   'signed zero endpoint')
        value = tiny(1.0_wp)
        call root_scalar('bisection', constant, a, b, xzero, fzero, iflag, &
                         ftol=value, atol=tol, maxiter=100)
        call check(iflag == 0 .and. xzero == a .and. fzero == value, 'ftol endpoint')
    end do

    write(*,'(a,i0,a,i0)') 'checks=', ncheck, ' failures=', nfailed
    if (nfailed /= 0) stop 1

contains

    function constant(x) result(f)
        real(wp), intent(in) :: x
        real(wp) :: f
        f = value + 0.0_wp*x
    end function

    function linear(x) result(f)
        real(wp), intent(in) :: x
        real(wp) :: f
        f = x - 0.5_wp
    end function

    function small_linear(x) result(f)
        real(wp), intent(in) :: x
        real(wp) :: f
        f = (x - 0.5_wp) * (4.0_wp * tiny(1.0_wp))
    end function

    function endpoint(x) result(f)
        real(wp), intent(in) :: x
        real(wp) :: f
        if (x == 0.0_wp) then
            f = -0.0_wp
        else
            f = x
        end if
    end function

    subroutine check(ok, description)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: description
        ncheck = ncheck + 1
        if (.not. ok) then
            nfailed = nfailed + 1
            write(*,'(a,a)') 'FAIL: ', description
        end if
    end subroutine

end program root_bracket_sign
