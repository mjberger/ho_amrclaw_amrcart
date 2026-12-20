c
c------------------------------------------------------------
c
       subroutine reg_slopes1(qp,qx,qy,mitot,mjtot,irr,lstgrd,
     &                   lwidth,hx,hy,xlow,ylow,mptr,nvar,istage)

       use amr_module
       implicit double precision(a-h,o-z)

       dimension q(nvar,mitot,mjtot),qx(nvar,mitot,mjtot),
     &           qy(nvar,mitot,mjtot),irr(mitot,mjtot)
       dimension qp(nvar,mitot,mjtot)
       dimension qxx(nvar,mitot,mjtot), qyy(nvar,mitot,mjtot)
       dimension qxy(nvar,mitot,mjtot)
       logical  quad, nolimiter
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
c  initialized in method (in case no slopes at all)


c
      if (ssw .eq. 0.d0) go to 99
c
! these are slopes for 2nd order, muscl, brought in from regular amrcart
! since ho version works in conserved vars, first need to convert to prim
       do j = 1, mjtot
       do i = 2, mitot-1
         if (irr(i,j).ne. lstgrd) cycle
         do m = 1, nvar
            ducc = qp(m,i+1,j) - qp(m,i-1,j)
            if (nolimiter) then
               qx(m,i,j) = 0.5d0*ducc/hx
            else
               dupc = qp(m,i+1,j) - qp(m,i,j)
               dumc = qp(m,i,j)   - qp(m,i-1,j)
               du = dmin1(dabs(dupc),dabs(dumc))
               du   = dmin1(2.d0*du, .5d0*dabs(ducc))
               fl = dmax1(0.d0,dsign(1.d0, dupc*dumc))
               qx(m,i,j) = du*dsign(1.d0,ducc)*fl/hx
            endif
         end do
       end do
       end do

       do j = 2, mjtot-1
       do i = 1, mitot
          if (irr(i,j) .ne. lstgrd) cycle
          do m = 1, nvar
             ducc = qp(m,i,j+1) - qp(m,i,j-1)
             if (nolimiter) then
                qy(m,i,j) = .5d0*ducc/hy
             else
                dupc = qp(m,i,j+1) - qp(m,i,j)
                dumc = qp(m,i,j)   - qp(m,i,j-1)
                du   = dmin1(dabs(dupc),dabs(dumc))
                du   = dmin1(2.d0*du, .5d0*dabs(ducc))
                fl = dmax1(0.d0,dsign(1.d0, dupc*dumc))
                qy(m,i,j) = du*dsign(1.d0,ducc)*fl/hy
             endif

          end do
       end do
       end do

 99    continue
       return
       end
