!*****************************************************************************************
!>
!  Fit a spline to scattered 2D data (e.g., values on an unstructured mesh),
!  evaluate it on a regular quad mesh, and then go back to the original points.
!
!  This is the workflow from [issue #7](https://github.com/jacobwilliams/splpak/issues/7):
!
!  1. fit a spline to the values at the scattered (unstructured mesh) points,
!  2. evaluate it on a regular quad mesh (or at any other points),
!  3. process the values on the quad mesh (e.g., filter them),
!  4. fit a spline to the quad mesh values and evaluate it at the original points.
!
!  It also shows the effect of `xtrap`. The node grid covers the bounding box
!  of the data, so the corners outside the circular domain have no data, and
!  a small nonzero `xtrap` is needed there. Its best value depends on the problem
!  (see the `xtrap` documentation in [[splcw]]).
!
!  Run with: `fpm run --example scattered_2d`

    program scattered_2d

    use splpak_module, wp => splpak_wp
    use fplotlib, only: dp, figure, subplot, scatter, contourf, colorbar, plot, &
                        title, xlabel, ylabel, suptitle, savefig

    implicit none

    integer,parameter :: ndim  = 2
    integer,parameter :: ndata = 2000                 !! number of scattered (unstructured mesh) points
    integer,parameter :: nodes(ndim) = [20,20]        !! spline node grid (controls the resolution)
    integer,parameter :: ncol  = product(nodes)       !! number of spline coefficients
    integer,parameter :: nwrk  = ncol + ncol*(ncol+5)/2 + 1  !! minimum size of the work array
    integer,parameter :: nq    = 50                   !! the regular quad mesh is `nq x nq`
    real(wp),parameter :: xtrap = 1.0e-4_wp           !! smoothing weight for data sparse areas

    real(wp) :: xdata(ndim,ndata), ydata(ndata)       !! scattered data
    real(wp) :: xq(ndim,nq*nq), yq(nq*nq)             !! quad mesh points and values
    real(wp) :: xmin(ndim), xmax(ndim), coef(ncol), r, t, xt, err
    real(wp),allocatable :: work(:)
    integer :: i, j, k, ierror
    integer,allocatable :: iseed(:)
    type(splpak_type) :: spline

    ! unstructured data: points in a disk of radius 1
    call random_seed(size=k)
    allocate(iseed(k)); iseed = 42
    call random_seed(put=iseed)
    do i = 1, ndata
        call random_number(r); call random_number(t)
        r = sqrt(r); t = 2.0_wp*acos(-1.0_wp)*t
        xdata(:,i) = [r*cos(t), r*sin(t)]
        ydata(i) = f(xdata(:,i))
    end do

    ! the spline node grid covers the bounding box of the data
    xmin = minval(xdata,dim=2)
    xmax = maxval(xdata,dim=2)
    allocate(work(nwrk))

    ! the effect of xtrap on the fit:
    write(*,'(A)') '   xtrap    max error at the data points'
    do k = 0, 6
        xt = 10.0_wp**(-k)
        call spline%initialize(ndim,xdata,ndim,ydata,ndata,xmin,xmax,nodes,&
                               xt,coef,ncol,work,nwrk,ierror)
        if (ierror/=0) error stop 'error in initialize'
        write(*,'(ES9.1,ES16.3)') xt, max_error(xdata,ydata)
    end do
    write(*,*) ''

    ! 1. fit the scattered data
    call spline%initialize(ndim,xdata,ndim,ydata,ndata,xmin,xmax,nodes,&
                           xtrap,coef,ncol,work,nwrk,ierror)
    if (ierror/=0) error stop 'error in initialize'

    ! 2. evaluate the spline on a regular quad mesh
    k = 0
    do j = 1, nq
        do i = 1, nq
            k = k + 1
            xq(:,k) = xmin + (xmax-xmin)*[real(i-1,wp),real(j-1,wp)]/real(nq-1,wp)
            yq(k) = spline%evaluate(ndim,xq(:,k),coef,xmin,xmax,nodes,ierror)
        end do
    end do
    write(*,'(A,ES10.3)') 'spline fit:  max error at the data points = ', max_error(xdata,ydata)
    write(*,'(A,ES10.3)') '             max error on the quad mesh   = ', max_error(xq,f_all(xq),inside=.true.)

    call make_plot()

    ! 3. process the quad mesh values here (e.g., filter yq)

    ! 4. fit the quad mesh values, and evaluate at the original points.
    !    (the quad mesh covers the whole node grid, so xtrap is not needed)
    !    note: without any processing in step 3, and with the same nodes, this
    !    reproduces the first spline exactly, so the error is the same as above.
    call spline%initialize(ndim,xq,ndim,yq,nq*nq,xmin,xmax,nodes,&
                           0.0_wp,coef,ncol,work,nwrk,ierror)
    if (ierror/=0) error stop 'error in initialize'
    write(*,'(A,ES10.3)') 'round trip:  max error at the data points = ', max_error(xdata,ydata)

    contains

        pure real(wp) function f(x) !! the data
        real(wp),intent(in) :: x(ndim)
        f = sin(3.0_wp*x(1))*cos(2.0_wp*x(2)) + 0.5_wp*x(1)*x(2)
        end function f

        pure function f_all(x) result(y) !! [[f]] at several points
        real(wp),intent(in) :: x(:,:)
        real(wp) :: y(size(x,2))
        integer :: m
        do m = 1, size(x,2)
            y(m) = f(x(:,m))
        end do
        end function f_all

        real(wp) function max_error(x,y,inside) !! max error of the current spline at the points `x`
        real(wp),intent(in) :: x(:,:), y(:)
        logical,intent(in),optional :: inside !! only check points inside the disk
        integer :: m, ierr
        max_error = 0.0_wp
        do m = 1, size(x,2)
            if (present(inside)) then
                if (norm2(x(:,m)) > 1.0_wp) cycle
            end if
            max_error = max(max_error, &
                            abs(spline%evaluate(ndim,x(:,m),coef,xmin,xmax,nodes,ierr) - y(m)))
        end do
        end function max_error

        subroutine make_plot() !! plot the data and the spline on the quad mesh
        integer,parameter :: nlev = 21 !! number of contour levels
        real(dp) :: zmin, zmax, levels(nlev), theta(101)
        integer :: m
        zmin = real(min(minval(ydata),minval(yq)),dp)
        zmax = real(max(maxval(ydata),maxval(yq)),dp)
        levels = [(zmin + (zmax-zmin)*real(m-1,dp)/real(nlev-1,dp), m=1,nlev)]
        theta  = [(2.0_dp*acos(-1.0_dp)*real(m-1,dp)/100.0_dp, m=1,101)]

        call figure(figsize=[14.0_dp,6.0_dp])
        call subplot(1,2,1)
        call scatter(real(xdata(1,:),dp), real(xdata(2,:),dp), s=6.0_dp, &
                     cvals=real(ydata,dp), cmap='viridis', vmin=zmin, vmax=zmax)
        call colorbar()
        call title('scattered data')
        call xlabel('x'); call ylabel('y')
        call subplot(1,2,2)
        call contourf(real(transpose(reshape(yq,[nq,nq])),dp), levels=levels, cmap='viridis', &
                      extent=real([xmin(1),xmax(1),xmin(2),xmax(2)],dp))
        call colorbar()
        call plot(cos(theta), sin(theta), 'w--', lw=1.5_dp) ! edge of the data
        call title('spline on the quad mesh (dashed: edge of the data)')
        call xlabel('x'); call ylabel('y')
        call suptitle('splpak: scattered 2D data')
        call savefig('scattered_2d.png')
        end subroutine make_plot

    end program scattered_2d
!*****************************************************************************************
