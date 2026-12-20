c
c------------------------------------------------------------
c
       subroutine reg_slopes3(q,qx,qy,qxx,qxy,qyy,mitot,mjtot,irr,
     &                        lstgrd,lwidth,hx,hy,xlow,ylow,mptr,
     &                        nvar,istage)

       use amr_module
       implicit double precision(a-h,o-z)

       dimension q(nvar,mitot,mjtot),qx(nvar,mitot,mjtot),
     &           qy(nvar,mitot,mjtot),irr(mitot,mjtot)
       dimension qxx(nvar,mitot,mjtot), qyy(nvar,mitot,mjtot)
       dimension qxy(nvar,mitot,mjtot)
       logical  quad, nolimiter
       logical all_nbors_exist2
       include "cuserdt.i"
       common /order2/ ssw, quad, nolimiter


c
c  Set all slopes, even for irregular or solid.
c  Will be fixed in slope routines for irregular/solid cells called afterwards

c      # ssw = slope switch (1. for slopes, 0 for donor cell 0 slopes)
c      # now set in amrcart
c
c   ssw = 0 for ctu (no slopes), 1 for muscl (second order).
c   compute slopes using muscl limiter
c   q contains either conserved or primitive variables
c
c  now set for quadratic reconstruction. Limiting done elsewhere
c  initialized to zero in method (in case no slopes at all)
c
c  this version converts to pointwise and then does pointwise derivatives
c  formulas should be high order quadratics

       hx2 = 2.d0*hx
       hy2 = 2.d0*hy
       hx12 = 12.d0*hx
       hy12 = 12.d0*hy
       hxsq = hx*hx
       hysq = hy*hy
c
c      compute second derivatives first
c      dont need second derivs to higher order than this
c      do j = 2, mjtot-1
c      do i = 2, mitot-1
c         qxx(:,i,j) = (q(:,i+1,j)-2.d0*q(:,i,j)+q(:,i-1,j))/hxsq
c         qyy(:,i,j) = (q(:,i,j+1)-2.d0*q(:,i,j)+q(:,i,j-1))/hysq
c         ! and while were at it, one more
c         qxy(:,i,j) =  ((q(:,i+1,j+1) - q(:,i-1,j+1))
c    &                 - (q(:,i+1,j-1) - q(:,i-1,j-1)))/(hx2*hy2)
c      end do
c      end do



       ! check special irregular pattern for ho quad in all_nbor2_exist2
       nco = 2  ! number of neighbors needed to 1 side in stencil
       ! need 2 for accurate enough first derivatives
       do j = 3, mjtot-2
       do i = 3, mitot-2
          if (.not.(all_nbors_exist2(i,j,irr,lstgrd,mitot,mjtot))) 
     &         cycle
          qxx(:,i,j) = (q(:,i+1,j)-2.d0*q(:,i,j)+q(:,i-1,j))/hxsq
          qyy(:,i,j) = (q(:,i,j+1)-2.d0*q(:,i,j)+q(:,i,j-1))/hysq
          qxy(:,i,j) =  ((q(:,i+1,j+1) - q(:,i-1,j+1))
     &                 - (q(:,i+1,j-1) - q(:,i-1,j-1)))/(hx2*hy2)
          qx(:,i,j) = (8.d0*(q(:,i+1,j)-q(:,i-1,j)) - 
     &                      (q(:,i+2,j)-q(:,i-2,j)))/hx12
          qy(:,i,j) = (8.d0*(q(:,i,j+1)-q(:,i,j-1)) - 
     &                      (q(:,i,j+2)-q(:,i,j-2)))/hy12
       end do
       end do

c
       return
       end
