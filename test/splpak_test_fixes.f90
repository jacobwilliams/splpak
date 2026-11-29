!*****************************************************************************************
!>
!  Regression tests for bugs introduced in the F77 -> F90 conversion.
!
!  The reference coefficients in this file were computed with the original
!  NCAR F77 double precision routines (`SPLCWD`, `BASCMPD`, `SUPRLD`).

    program splpak_test_fixes

    use splpak_module, wp => splpak_wp
    use iso_fortran_env

    implicit none

    real(wp),parameter :: tol = sqrt(epsilon(1.0_wp)) !! tolerance for comparing to the F77 results
    integer :: nfail = 0 !! number of failed checks

    call test_out_of_range_data_1d()
    call test_out_of_range_data_2d()
    call test_suprls_error_return()
    call test_splde_errors()
    call test_evaluate_fresh_object()

    if (nfail > 0) then
        write(*,'(A,I0,A)') 'splpak_test_fixes: ', nfail, ' check(s) FAILED'
        error stop 1
    end if
    write(*,'(A)') 'splpak_test_fixes: all checks passed'

    contains

    !*************************************************************************************
    !>
    !  Data points outside the node grid must not be counted when determining
    !  data-sparse rectangles (they were being assigned to the wrong node).

    subroutine test_out_of_range_data_1d()

        integer,parameter :: ndata = 25
        integer,parameter :: nodes(1) = [10]
        integer,parameter :: ncol = 10
        real(wp),parameter :: coef_f77(ncol) = [ &
            -1.9989662953366999E-001_wp,  8.5309870070919044E-002_wp, -3.0630645521259481E-001_wp, &
             7.1660572112116094E-001_wp,  8.4801098881799220E-001_wp,  9.7940715421100843E-001_wp, &
             1.1107843489483025E+000_wp,  1.2421327046779662E+000_wp,  6.8672117652404563E-001_wp, &
            -6.2109064019470761E-001_wp ]

        real(wp) :: xdata(1,ndata), ydata(ndata), wdata(ndata)
        real(wp) :: coef(ncol), work(ncol*(ncol+1))
        integer :: i, ierror
        type(splpak_type) :: solver

        ! 20 points clustered in [0,0.3] and 5 points beyond XMAX:
        do i = 1, 20
            xdata(1,i) = 0.3_wp*real(i-1,wp)/19.0_wp
        end do
        do i = 21, ndata
            xdata(1,i) = 1.5_wp + 0.25_wp*real(i-21,wp)
        end do
        ydata = xdata(1,:)**2
        wdata = 1.0_wp

        call solver%initialize(1,xdata,1,ydata,wdata,ndata,[0.0_wp],[1.0_wp],nodes,&
                               1.0_wp,coef,ncol,work,size(work),ierror)
        call check(ierror==0, 'out-of-range data 1d: ierror')
        call check(maxval(abs(coef-coef_f77)) < tol, 'out-of-range data 1d: coef matches F77')

    end subroutine test_out_of_range_data_1d
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  2D version: some points are in range in `x(1)` but out of range in `x(2)`.

    subroutine test_out_of_range_data_2d()

        integer,parameter :: ndata = 41
        integer,parameter :: nodes(2) = [5,5]
        integer,parameter :: ncol = 25
        real(wp),parameter :: coef_f77(ncol) = [ &
            -1.5736976941836722E-001_wp,  1.2906604622410003E-001_wp, -2.5281151899015381E-001_wp, &
            -1.2959487761074881E-001_wp,  1.2639699433900839E-001_wp,  6.4101244957364967E-002_wp, &
            -5.2884303630704031E-002_wp,  2.1407482637895342E-001_wp,  1.1025501587247179E-001_wp, &
            -1.0705823565087942E-001_wp, -2.5313729471608709E-001_wp,  2.4664673247526700E-001_wp, &
             5.0650328073352269E-001_wp,  2.5976114727922911E-001_wp, -2.5339114179571381E-001_wp, &
            -1.4650989223729505E-001_wp,  1.4327553715271624E-001_wp,  2.9300659142807517E-001_wp, &
             1.4969232336282917E-001_wp, -1.4651065589554724E-001_wp,  1.2669379580076712E-001_wp, &
            -1.2341376946484051E-001_wp, -2.5328818941475134E-001_wp, -1.2981252900913945E-001_wp, &
             1.2658559284901399E-001_wp ]

        real(wp) :: xdata(2,ndata), ydata(ndata), wdata(ndata)
        real(wp) :: coef(ncol), work(1000)
        integer :: i, j, k, ierror
        type(splpak_type) :: solver

        ! 6x6 points in [0,0.5]^2 and 5 points with x(2) beyond XMAX(2):
        k = 0
        do j = 1, 6
            do i = 1, 6
                k = k + 1
                xdata(1,k) = 0.1_wp*real(i-1,wp)
                xdata(2,k) = 0.1_wp*real(j-1,wp)
            end do
        end do
        do i = 1, 5
            k = k + 1
            xdata(1,k) = 0.2_wp*real(i-1,wp)
            xdata(2,k) = 1.5_wp
        end do
        ydata = xdata(1,:) + xdata(2,:)**2
        wdata = 1.0_wp

        call solver%initialize(2,xdata,2,ydata,wdata,ndata,[0.0_wp,0.0_wp],[1.0_wp,1.0_wp],&
                               nodes,1.0_wp,coef,ncol,work,size(work),ierror)
        call check(ierror==0, 'out-of-range data 2d: ierror')
        call check(maxval(abs(coef-coef_f77)) < tol, 'out-of-range data 2d: coef matches F77')

    end subroutine test_out_of_range_data_2d
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  A [[suprls]] failure must stop [[splcw]], and the object must be
    !  reusable afterwards.

    subroutine test_suprls_error_return()

        integer,parameter :: ndata = 20
        integer,parameter :: nodes(1) = [10]
        integer,parameter :: ncol = 10
        real(wp) :: xdata(1,ndata), ydata(ndata)
        real(wp) :: coef(ncol), work(ncol*(ncol+1)), f
        integer :: i, ierror
        type(splpak_type) :: solver

        do i = 1, ndata
            xdata(1,i) = real(i-1,wp)/real(ndata-1,wp)
        end do
        ydata = 2.0_wp*xdata(1,:)

        ! work array too small for suprls -> must fail with 107:
        call solver%initialize(1,xdata,1,ydata,ndata,[0.0_wp],[1.0_wp],nodes,&
                               1.0_wp,coef,ncol,work,ncol+30,ierror)
        call check(ierror==107, 'suprls error: ierror = 107')

        ! the same object must still work with a large enough work array:
        call solver%initialize(1,xdata,1,ydata,ndata,[0.0_wp],[1.0_wp],nodes,&
                               1.0_wp,coef,ncol,work,size(work),ierror)
        call check(ierror==0, 'suprls error: reinitialize ierror')
        f = solver%evaluate(1,[0.5_wp],coef,[0.0_wp],[1.0_wp],nodes,ierror)
        call check(ierror==0 .and. abs(f-1.0_wp)<1.0e-6_wp, 'suprls error: reinitialize result')

    end subroutine test_suprls_error_return
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  [[splde]] must return a defined value (zero) without evaluating
    !  when the inputs are invalid.

    subroutine test_splde_errors()

        integer,parameter :: nodes(1) = [4]
        real(wp),parameter :: coef(4) = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
        real(wp) :: f
        integer :: ierror
        type(splpak_type) :: solver

        f = solver%evaluate(1,[0.5_wp],[3],coef,[0.0_wp],[1.0_wp],nodes,ierror)
        call check(ierror==104 .and. f==0.0_wp, 'splde: nderiv > 2')

        f = solver%evaluate(1,[0.5_wp],[-1],coef,[0.0_wp],[1.0_wp],nodes,ierror)
        call check(ierror==104 .and. f==0.0_wp, 'splde: nderiv < 0')

        f = solver%evaluate(1,[0.5_wp],coef,[0.0_wp],[1.0_wp],[3],ierror)
        call check(ierror==102 .and. f==0.0_wp, 'splde: nodes < 4')

        f = solver%evaluate(1,[0.5_wp],coef,[1.0_wp],[1.0_wp],nodes,ierror)
        call check(ierror==103 .and. f==0.0_wp, 'splde: xmin = xmax')

    end subroutine test_splde_errors
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  The spline can be evaluated with an object that was not used to compute
    !  the coefficients, and `coef` is `intent(in)` (this also passes a
    !  `parameter` array in [[test_splde_errors]], which would not compile
    !  if `coef` were `intent(out)`).

    subroutine test_evaluate_fresh_object()

        integer,parameter :: ndata = 20
        integer,parameter :: nodes(1) = [10]
        integer,parameter :: ncol = 10
        real(wp) :: xdata(1,ndata), ydata(ndata)
        real(wp) :: coef(ncol), work(ncol*(ncol+1)), x
        integer :: i, ierror
        type(splpak_type) :: solver

        do i = 1, ndata
            xdata(1,i) = real(i-1,wp)/real(ndata-1,wp)
        end do
        ydata = sin(xdata(1,:))
        call solver%initialize(1,xdata,1,ydata,ndata,[0.0_wp],[1.0_wp],nodes,&
                               1.0_wp,coef,ncol,work,size(work),ierror)
        call check(ierror==0, 'fresh object: initialize')

        do i = 0, 10
            x = real(i,wp)/10.0_wp
            call check(abs(eval_fresh(coef,x) - &
                           solver%evaluate(1,[x],coef,[0.0_wp],[1.0_wp],nodes,ierror)) == 0.0_wp, &
                       'fresh object: same value as original object')
        end do

        ! invalid nderiv with real coefficients must not be evaluated:
        x = solver%evaluate(1,[0.5_wp],[3],coef,[0.0_wp],[1.0_wp],nodes,ierror)
        call check(ierror==104 .and. x==0.0_wp, 'splde: nderiv > 2 with fitted coef')

    end subroutine test_evaluate_fresh_object
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Evaluate with a brand new [[splpak_type]] and an `intent(in)` `coef`.

    function eval_fresh(coef,x) result(f)

        real(wp),intent(in) :: coef(:)
        real(wp),intent(in) :: x
        real(wp) :: f

        type(splpak_type) :: fresh
        integer :: ierror

        f = fresh%evaluate(1,[x],coef,[0.0_wp],[1.0_wp],[10],ierror)
        if (ierror/=0) f = huge(1.0_wp)

    end function eval_fresh
    !*************************************************************************************

    !*************************************************************************************
    subroutine check(ok,name)

        logical,intent(in) :: ok
        character(len=*),intent(in) :: name

        if (ok) then
            write(*,'(A)') '  PASS: '//name
        else
            write(*,'(A)') '  FAIL: '//name
            nfail = nfail + 1
        end if

    end subroutine check
    !*************************************************************************************

    end program splpak_test_fixes
!*****************************************************************************************
