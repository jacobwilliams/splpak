!*****************************************************************************************
!>
!  Tests for multidimensional (`ndim > 1`) data sets.
!
!  * Exact reproduction of multilinear functions (and their derivatives)
!    for `ndim` = 2 to 5. These lie in the tensor product natural spline
!    space, so the fit should be exact to roundoff.
!  * 3D and 4D scattered, weighted, partially data-sparse fits compared
!    to the original NCAR F77 double precision code (`SPLCWD`/`SPLFED`).
!  * Consistency of all partial derivatives (`nderiv` in `{0,1,2}^3`)
!    with central differences.
!  * Weight handling and work array size in 3D.
!  * Accuracy and convergence for a smooth 2D function.

    program splpak_test_nd

    use splpak_module, wp => splpak_wp
    use iso_fortran_env

    implicit none

    real(wp),parameter :: tol_ref = sqrt(epsilon(1.0_wp)) !! tolerance for comparing to the F77 results
    integer :: nfail = 0 !! number of failed checks

    call test_multilinear(2, [4,5],     [-1.0_wp, 0.0_wp], [1.0_wp, 3.0_wp])
    call test_multilinear(3, [4,5,6],   [ 0.0_wp,-2.0_wp, 1.0_wp], [1.0_wp, 2.0_wp, 4.0_wp])
    call test_multilinear(4, [4,4,5,4], [ 0.0_wp, 0.0_wp,-1.0_wp, 2.0_wp], [1.0_wp, 2.0_wp, 1.0_wp, 3.0_wp])
    call test_multilinear(5, [4,4,4,4,4], [0.0_wp,-1.0_wp,0.0_wp,1.0_wp,0.0_wp], [1.0_wp,1.0_wp,2.0_wp,2.0_wp,0.5_wp])

    call test_vs_f77_3d()
    call test_vs_f77_4d()
    call test_derivatives_fd_3d()
    call test_weights_3d()
    call test_smooth_2d()

    if (nfail > 0) then
        write(*,'(A,I0,A)') 'splpak_test_nd: ', nfail, ' check(s) FAILED'
        error stop 1
    end if
    write(*,'(A)') 'splpak_test_nd: all checks passed'

    contains

    !*************************************************************************************
    !>
    !  Fit a multilinear function
    !  `f = c0 + sum a(k) x(k) + sum_{k<l} b(k,l) x(k) x(l) + d prod x(k)`
    !  sampled on a full tensor grid (no smoothing constraints). Each term
    !  is a product of 1D linear functions, which are natural splines, so the
    !  spline must reproduce `f` and all its partial derivatives exactly,
    !  including at points outside the grid (linear extrapolation).

    subroutine test_multilinear(ndim,nodes,xmin,xmax)

        integer,intent(in) :: ndim
        integer,intent(in) :: nodes(ndim)
        real(wp),intent(in) :: xmin(ndim), xmax(ndim)

        integer,parameter :: npts = 20 !! number of evaluation points

        real(wp),dimension(:,:),allocatable :: xdata, p
        real(wp),dimension(:),allocatable :: ydata, coef, work
        integer,dimension(ndim) :: npd, idx, nderiv
        integer :: ncol, ndata, nwrk, i, j, k, l, ierror
        real(wp) :: f, tru, errmax, scale
        type(splpak_type) :: solver
        character(len=*),parameter :: fmt = '(A,I0,A)'
        character(len=100) :: name

        ncol  = product(nodes)
        npd   = nodes + 1         ! data points per dimension
        ndata = product(npd)
        nwrk  = ncol + ncol*(ncol+5)/2 + 1
        allocate(xdata(ndim,ndata), ydata(ndata), coef(ncol), work(nwrk), p(ndim,npts))

        ! data on a full tensor grid spanning [xmin,xmax]:
        idx = 0
        do i = 1, ndata
            do k = 1, ndim
                xdata(k,i) = xmin(k) + (xmax(k)-xmin(k))*real(idx(k),wp)/real(npd(k)-1,wp)
            end do
            ydata(i) = fml(xdata(:,i))
            do k = 1, ndim  ! next grid index
                idx(k) = idx(k) + 1
                if (idx(k) < npd(k)) exit
                idx(k) = 0
            end do
        end do

        call solver%initialize(ndim,xdata,ndim,ydata,ndata,xmin,xmax,nodes,&
                               0.0_wp,coef,ncol,work,nwrk,ierror)
        write(name,fmt) 'multilinear ', ndim, 'd: ierror'
        call check(ierror==0, trim(name))
        if (ierror/=0) return

        call eval_points(ndim,npts,xmin,xmax,p)
        scale = 1.0_wp + maxval(abs(ydata))
        errmax = 0.0_wp

        ! values, all 1st derivatives, and all 2nd derivatives:
        do j = 1, npts
            nderiv = 0
            f = solver%evaluate(ndim,p(:,j),coef,xmin,xmax,nodes,ierror)
            errmax = max(errmax, abs(f - fml(p(:,j))))
            do k = 1, ndim
                do l = k, ndim
                    nderiv = 0
                    nderiv(k) = nderiv(k) + 1
                    nderiv(l) = nderiv(l) + 1
                    f = solver%evaluate(ndim,p(:,j),nderiv,coef,xmin,xmax,nodes,ierror)
                    tru = 0.0_wp
                    if (k/=l) tru = dfml(p(:,j),k,l)  ! d2f/dx(k)^2 = 0
                    errmax = max(errmax, abs(f - tru))
                end do
                nderiv = 0
                nderiv(k) = 1
                f = solver%evaluate(ndim,p(:,j),nderiv,coef,xmin,xmax,nodes,ierror)
                errmax = max(errmax, abs(f - dfml(p(:,j),k)))
            end do
        end do
        write(name,fmt) 'multilinear ', ndim, 'd: values and derivatives exact'
        ! (the least squares system becomes less well conditioned as ndim grows,
        !  so allow for that; any real error here is O(1))
        call check(errmax < 1.0e6_wp*epsilon(1.0_wp)*scale, trim(name), errmax)

    end subroutine test_multilinear
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Multilinear test function.

    pure real(wp) function fml(x)
        real(wp),intent(in) :: x(:)
        integer :: k, l
        fml = 0.5_wp + 0.1_wp*product(x)
        do k = 1, size(x)
            fml = fml + real(k,wp)*x(k)
            do l = k+1, size(x)
                fml = fml + real(k-l,wp)/real(k+l,wp)*x(k)*x(l)
            end do
        end do
    end function fml
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Derivative of [[fml]] with respect to `x(k)`, or to `x(k)` and `x(l)`
    !  (`k /= l`) if `l` is present.

    pure real(wp) function dfml(x,k,l)
        real(wp),intent(in) :: x(:)
        integer,intent(in) :: k
        integer,intent(in),optional :: l
        integer :: m
        logical :: mask(size(x))
        mask = .true.; mask(k) = .false.
        if (present(l)) then
            mask(l) = .false.
            dfml = 0.1_wp*product(x,mask) + real(min(k,l)-max(k,l),wp)/real(k+l,wp)
        else
            dfml = 0.1_wp*product(x,mask) + real(k,wp)
            do m = 1, size(x)
                if (m/=k) dfml = dfml + real(min(k,m)-max(k,m),wp)/real(k+m,wp)*x(m)
            end do
        end if
    end function dfml
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  3D scattered, weighted data with data-sparse regions and points
    !  outside the grid, compared to the original F77 code. Also checks
    !  that the result does not depend on the size of the work array
    !  (which changes how [[suprls]] batches the rows).

    subroutine test_vs_f77_3d()

        integer,parameter :: ndim = 3, ndata = 150, npts = 8
        integer,parameter :: nodes(ndim) = [4,5,6]
        integer,parameter :: ncol = product(nodes)
        integer,parameter :: nwrk_min = ncol + ncol*(ncol+5)/2 + 1
        real(wp),parameter :: xmin(ndim) = [0.0_wp, 0.0_wp,-1.0_wp]
        real(wp),parameter :: xmax(ndim) = [1.0_wp, 2.0_wp, 1.0_wp]
        real(wp),parameter :: f77(npts) = [ &
            9.8192195097069035E-001_wp,  4.1793382234955789E-001_wp,  1.0906686712912577E+000_wp, &
            8.2898309723188457E-001_wp,  4.0826709383743515E-001_wp,  9.8782046332943585E-001_wp, &
            4.6624185139049074E-001_wp,  2.4756965496219077E+000_wp ]

        real(wp) :: xdata(ndim,ndata), ydata(ndata), wdata(ndata), p(ndim,npts)
        real(wp) :: coef(ncol), coef_min(ncol), work(20000), f(npts)
        integer :: j, ierror
        type(splpak_type) :: solver

        call make_data(ndim,ndata,xmin,xmax,xdata,ydata,wdata)
        call eval_points(ndim,npts,xmin,xmax,p)

        call solver%initialize(ndim,xdata,ndim,ydata,wdata,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef,ncol,work,size(work),ierror)
        call check(ierror==0, 'F77 3d: ierror')
        do j = 1, npts
            f(j) = solver%evaluate(ndim,p(:,j),coef,xmin,xmax,nodes,ierror)
        end do
        call check(maxval(abs(f-f77)/(1.0_wp+abs(f77))) < tol_ref, 'F77 3d: values match F77', &
                   maxval(abs(f-f77)/(1.0_wp+abs(f77))))

        ! minimum work array (rotations instead of householder in suprls):
        call solver%initialize(ndim,xdata,ndim,ydata,wdata,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef_min,ncol,work,nwrk_min,ierror)
        call check(ierror==0, 'F77 3d: minimum nwrk ierror')
        call check(maxval(abs(coef-coef_min)) < tol_ref*(1.0_wp+maxval(abs(coef))), &
                   'F77 3d: minimum nwrk gives same coef', maxval(abs(coef-coef_min)))

        call solver%initialize(ndim,xdata,ndim,ydata,wdata,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef_min,ncol,work,nwrk_min-1,ierror)
        call check(ierror==107, 'F77 3d: nwrk too small gives 107')

    end subroutine test_vs_f77_3d
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  4D version of [[test_vs_f77_3d]].

    subroutine test_vs_f77_4d()

        integer,parameter :: ndim = 4, ndata = 400, npts = 8
        integer,parameter :: nodes(ndim) = [4,4,4,5]
        integer,parameter :: ncol = product(nodes)
        real(wp),parameter :: xmin(ndim) = [0.0_wp, 0.0_wp,-1.0_wp, 0.0_wp]
        real(wp),parameter :: xmax(ndim) = [1.0_wp, 2.0_wp, 1.0_wp, 1.0_wp]
        real(wp),parameter :: f77(npts) = [ &
            1.2516887494305506E+000_wp,  8.8747142883452801E-001_wp,  1.2146859009945756E+000_wp, &
            1.1261805080333882E+000_wp,  6.2530214388158123E-001_wp,  1.1538688760957856E+000_wp, &
            7.7581991348188339E-001_wp,  2.4700632550666666E+000_wp ]

        real(wp) :: xdata(ndim,ndata), ydata(ndata), wdata(ndata), p(ndim,npts)
        real(wp) :: coef(ncol), f(npts)
        real(wp),allocatable :: work(:)
        integer :: j, ierror
        type(splpak_type) :: solver

        allocate(work(120000))
        call make_data(ndim,ndata,xmin,xmax,xdata,ydata,wdata)
        call eval_points(ndim,npts,xmin,xmax,p)

        call solver%initialize(ndim,xdata,ndim,ydata,wdata,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef,ncol,work,size(work),ierror)
        call check(ierror==0, 'F77 4d: ierror')
        do j = 1, npts
            f(j) = solver%evaluate(ndim,p(:,j),coef,xmin,xmax,nodes,ierror)
        end do
        call check(maxval(abs(f-f77)/(1.0_wp+abs(f77))) < tol_ref, 'F77 4d: values match F77', &
                   maxval(abs(f-f77)/(1.0_wp+abs(f77))))

    end subroutine test_vs_f77_4d
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Every partial derivative available from [[splde]] (`nderiv` in `{0,1,2}^3`)
    !  must agree with a central difference of the next lower derivative.

    subroutine test_derivatives_fd_3d()

        integer,parameter :: ndim = 3, ndata = 150, npts = 10
        integer,parameter :: nodes(ndim) = [4,5,6]
        integer,parameter :: ncol = product(nodes)
        real(wp),parameter :: xmin(ndim) = [0.0_wp, 0.0_wp,-1.0_wp]
        real(wp),parameter :: xmax(ndim) = [1.0_wp, 2.0_wp, 1.0_wp]

        real(wp) :: xdata(ndim,ndata), ydata(ndata), wdata(ndata), p(ndim,npts)
        real(wp) :: coef(ncol), work(20000), h(ndim), xp(ndim), xm(ndim)
        real(wp) :: d, dfd, errmax
        integer :: nderiv(ndim), nd_hi(ndim), i1, i2, i3, k, j, ierror, ncheck
        type(splpak_type) :: solver

        call make_data(ndim,ndata,xmin,xmax,xdata,ydata,wdata)
        call solver%initialize(ndim,xdata,ndim,ydata,wdata,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef,ncol,work,size(work),ierror)
        call check(ierror==0, 'derivatives 3d: ierror')

        ! points inside the grid:
        do j = 1, npts
            do k = 1, ndim
                p(k,j) = xmin(k) + (xmax(k)-xmin(k))*qr(j+2000,k)
            end do
        end do
        h = 1.0e-5_wp*(xmax-xmin)

        errmax = 0.0_wp
        ncheck = 0
        do i3 = 0, 2
        do i2 = 0, 2
        do i1 = 0, 2
            nderiv = [i1,i2,i3]
            do k = 1, ndim
                if (nderiv(k) == 2) cycle
                nd_hi = nderiv
                nd_hi(k) = nd_hi(k) + 1
                do j = 1, npts
                    xp = p(:,j); xp(k) = xp(k) + h(k)
                    xm = p(:,j); xm(k) = xm(k) - h(k)
                    dfd = (solver%evaluate(ndim,xp,nderiv,coef,xmin,xmax,nodes,ierror) - &
                           solver%evaluate(ndim,xm,nderiv,coef,xmin,xmax,nodes,ierror)) / (2.0_wp*h(k))
                    d = solver%evaluate(ndim,p(:,j),nd_hi,coef,xmin,xmax,nodes,ierror)
                    errmax = max(errmax, abs(d-dfd)/(1.0_wp+abs(d)))
                    ncheck = ncheck + 1
                end do
            end do
        end do
        end do
        end do
        call check(ncheck==54*npts .and. errmax < 1.0e-5_wp, &
                   'derivatives 3d: all splde derivatives match finite differences', errmax)

    end subroutine test_derivatives_fd_3d
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Weight handling in 3D:
    !
    !  * [[splcc]] is the same as [[splcw]] with unit weights.
    !  * A zero-weight data point is the same as removing it.
    !  * Scaling all the weights by a constant does not change the fit.

    subroutine test_weights_3d()

        integer,parameter :: ndim = 3, ndata = 150
        integer,parameter :: nodes(ndim) = [4,5,6]
        integer,parameter :: ncol = product(nodes)
        real(wp),parameter :: xmin(ndim) = [0.0_wp, 0.0_wp,-1.0_wp]
        real(wp),parameter :: xmax(ndim) = [1.0_wp, 2.0_wp, 1.0_wp]

        real(wp) :: xdata(ndim,ndata), ydata(ndata), wdata(ndata), w(ndata)
        real(wp) :: coef1(ncol), coef2(ncol), work(20000), cmax
        integer :: ierror, ierror2
        type(splpak_type) :: solver

        call make_data(ndim,ndata,xmin,xmax,xdata,ydata,wdata)

        ! splcc vs. splcw with unit weights:
        w = 1.0_wp
        call solver%initialize(ndim,xdata,ndim,ydata,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef1,ncol,work,size(work),ierror)
        call solver%initialize(ndim,xdata,ndim,ydata,w,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef2,ncol,work,size(work),ierror2)
        call check(ierror==0 .and. ierror2==0 .and. all(coef1==coef2), &
                   'weights 3d: splcc same as unit weights')

        ! zero weight on the last 10 points vs. leaving them out:
        w = wdata
        w(ndata-9:) = 0.0_wp
        call solver%initialize(ndim,xdata,ndim,ydata,w,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef1,ncol,work,size(work),ierror)
        call solver%initialize(ndim,xdata(:,1:ndata-10),ndim,ydata(1:ndata-10),wdata(1:ndata-10),&
                               ndata-10,xmin,xmax,nodes,1.0_wp,coef2,ncol,work,size(work),ierror2)
        call check(ierror==0 .and. ierror2==0 .and. all(coef1==coef2), &
                   'weights 3d: zero weight same as removing the point')

        ! all weights scaled by a constant:
        call solver%initialize(ndim,xdata,ndim,ydata,wdata,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef1,ncol,work,size(work),ierror)
        w = 3.7_wp*wdata
        call solver%initialize(ndim,xdata,ndim,ydata,w,ndata,xmin,xmax,nodes,&
                               1.0_wp,coef2,ncol,work,size(work),ierror2)
        cmax = maxval(abs(coef1-coef2))
        call check(ierror==0 .and. ierror2==0 .and. &
                   cmax < 1.0e3_wp*epsilon(1.0_wp)*(1.0_wp+maxval(abs(coef1))), &
                   'weights 3d: scaling all weights does not change the fit', cmax)

    end subroutine test_weights_3d
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Least squares fit of a smooth 2D function on dense data: check the
    !  accuracy of the value and derivatives, and that the error decreases
    !  as the number of nodes is increased.
    !
    !@note `xtrap = 0` is used here. The data is dense everywhere, but on a
    !      regular data grid the nearest-node counts in [[splcw]] alias with
    !      the node spacing (e.g., 9 vs. 16 points per node for 40x40 data and
    !      12x12 nodes), so some nodes are flagged as data sparse and the
    !      smoothing constraints then limit the accuracy.

    subroutine test_smooth_2d()

        integer,parameter :: ndim = 2, m = 40, ndata = m*m, npts = 200
        real(wp),parameter :: xmin(ndim) = [0.0_wp, 0.0_wp]
        real(wp),parameter :: xmax(ndim) = [2.0_wp, 3.0_wp]

        real(wp) :: xdata(ndim,ndata), ydata(ndata), p(ndim,npts)
        real(wp),allocatable :: coef(:), work(:)
        real(wp) :: err(3,2), x, y
        integer :: nodes(ndim), i, j, k, n, ierror, ncol
        type(splpak_type) :: solver

        k = 0
        do j = 1, m
            do i = 1, m
                k = k + 1
                xdata(1,k) = xmin(1) + (xmax(1)-xmin(1))*real(i-1,wp)/real(m-1,wp)
                xdata(2,k) = xmin(2) + (xmax(2)-xmin(2))*real(j-1,wp)/real(m-1,wp)
                ydata(k) = exp(-xdata(1,k))*sin(xdata(2,k))
            end do
        end do
        do j = 1, npts
            do k = 1, ndim
                p(k,j) = xmin(k) + (xmax(k)-xmin(k))*qr(j+3000,k)
            end do
        end do

        do n = 1, 2
            nodes = [6,6]*n     ! 6x6 and 12x12 nodes
            ncol = product(nodes)
            allocate(coef(ncol), work(ncol*(ncol+1)))
            call solver%initialize(ndim,xdata,ndim,ydata,ndata,xmin,xmax,nodes,&
                                   0.0_wp,coef,ncol,work,size(work),ierror)
            call check(ierror==0, 'smooth 2d: ierror')
            err(:,n) = 0.0_wp
            do j = 1, npts
                x = p(1,j); y = p(2,j)
                err(1,n) = max(err(1,n), abs(solver%evaluate(ndim,p(:,j),coef,xmin,xmax,nodes,ierror) &
                                             - exp(-x)*sin(y)))
                err(2,n) = max(err(2,n), abs(solver%evaluate(ndim,p(:,j),[1,0],coef,xmin,xmax,nodes,ierror) &
                                             + exp(-x)*sin(y)))
                err(3,n) = max(err(3,n), abs(solver%evaluate(ndim,p(:,j),[1,1],coef,xmin,xmax,nodes,ierror) &
                                             + exp(-x)*cos(y)))
            end do
            deallocate(coef, work)
        end do

        call check(err(1,1) < 1.0e-2_wp, 'smooth 2d: 6x6 nodes value error',  err(1,1))
        call check(err(1,2) < 2.0e-3_wp, 'smooth 2d: 12x12 nodes value error', err(1,2))
        call check(err(2,2) < 7.0e-2_wp, 'smooth 2d: 12x12 nodes df/dx error', err(2,2))
        call check(err(3,2) < 1.0e-1_wp, 'smooth 2d: 12x12 nodes d2f/dxdy error', err(3,2))
        ! halving the node spacing: the value error is O(h^2). The derivative
        ! errors are larger near the boundary (the natural spline has zero 2nd
        ! derivative there, but this function does not), so expect less.
        call check(err(1,2) < err(1,1)/3.0_wp, 'smooth 2d: value error decreases with more nodes', &
                   err(1,1)/err(1,2))
        call check(all(err(2:3,2) < err(2:3,1)/2.0_wp), &
                   'smooth 2d: derivative errors decrease with more nodes')

    end subroutine test_smooth_2d
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Quasi-random number in `[0,1)`. Deterministic, and identical to the
    !  driver used to generate the F77 reference values.

    pure real(wp) function qr(i,k)
        integer,intent(in) :: i, k
        real(wp),parameter :: alpha(5) = [0.41421356237309515_wp, 0.7320508075688772_wp, &
                                          0.2360679774997898_wp,  0.6457513110645907_wp, &
                                          0.3166247903554_wp]
        qr = modulo(real(i,wp)*alpha(k), 1.0_wp)
    end function qr
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Scattered, weighted data. `x(1)` is mostly in the lower 60% of its
    !  range (so the rest of the grid is data sparse), and the last 5
    !  points are outside the grid in `x(1)`.

    subroutine make_data(ndim,ndata,xmin,xmax,xdata,ydata,wdata)
        integer,intent(in) :: ndim, ndata
        real(wp),intent(in) :: xmin(ndim), xmax(ndim)
        real(wp),intent(out) :: xdata(ndim,ndata), ydata(ndata), wdata(ndata)
        integer :: i, k
        do i = 1, ndata
            do k = 1, ndim
                xdata(k,i) = xmin(k) + (xmax(k)-xmin(k))*qr(i,k)
            end do
            if (i > ndata-5) then
                xdata(1,i) = xmin(1) + 1.3_wp*(xmax(1)-xmin(1))
            else
                xdata(1,i) = xmin(1) + 0.6_wp*(xmax(1)-xmin(1))*qr(i,1)
            end if
            ydata(i) = fnd(xdata(:,i))
            wdata(i) = 0.5_wp + qr(i,ndim+1)
        end do
    end subroutine make_data
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Smooth test function for [[make_data]] (3D or 4D).

    pure real(wp) function fnd(x)
        real(wp),intent(in) :: x(:)
        fnd = sin(x(1)) + x(2)*x(3) + x(1)*x(2)**2
        if (size(x) > 3) fnd = fnd + cos(x(4))*x(1)
    end function fnd
    !*************************************************************************************

    !*************************************************************************************
    !>
    !  Evaluation points, spanning 10% past each side of the grid.

    subroutine eval_points(ndim,npts,xmin,xmax,p)
        integer,intent(in) :: ndim, npts
        real(wp),intent(in) :: xmin(ndim), xmax(ndim)
        real(wp),intent(out) :: p(ndim,npts)
        integer :: j, k
        do j = 1, npts
            do k = 1, ndim
                p(k,j) = xmin(k) + (xmax(k)-xmin(k))*(1.2_wp*qr(j+1000,k) - 0.1_wp)
            end do
        end do
    end subroutine eval_points
    !*************************************************************************************

    !*************************************************************************************
    subroutine check(ok,name,val)

        logical,intent(in) :: ok
        character(len=*),intent(in) :: name
        real(wp),intent(in),optional :: val !! value to print

        character(len=:),allocatable :: str
        character(len=30) :: vstr

        str = name
        if (present(val)) then
            write(vstr,'(ES12.4)') val
            str = str//' ['//trim(adjustl(vstr))//']'
        end if
        if (ok) then
            write(*,'(A)') '  PASS: '//str
        else
            write(*,'(A)') '  FAIL: '//str
            nfail = nfail + 1
        end if

    end subroutine check
    !*************************************************************************************

    end program splpak_test_nd
!*****************************************************************************************
