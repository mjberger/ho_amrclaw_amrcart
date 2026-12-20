c
c---------------------------------------------------------------------
c
c
      subroutine irregFlux_gauss(q,firreg,irr,mitot,mjtot,
     &                 dx,dy,lstgrd,xlow,ylow,mptr,qx,qy,qxx,qxy,qyy,
     &                 lwidth, nvar, time)

      use amr_module

      implicit double precision (a-h,o-z)

      dimension q(nvar,mitot,mjtot), irr(mitot,mjtot)
      dimension qx(nvar,mitot,mjtot),qy(nvar,mitot,mjtot)
      dimension qxx(nvar,mitot,mjtot),qyy(nvar,mitot,mjtot)
      dimension qxy(nvar,mitot,mjtot)
      dimension firreg(nvar,-1:irrsize)
      dimension Uout(nvar)
c
c     # modified to give exact boundry flux for ssv using circular arcs

c     # Compute irregular flux in cut cells. Solve Riemann problems
c     # assume there are less than mtsize irregular cell sides on 
c     # any particular grid.
c
c ###
      logical  debug,quad, nolimiter
      logical on_bottom
      integer  xrp, yrp

      common /userdt/ cflcart,gamma,gamma1,xprob,yprob,alpha,Re,iprob,
     .                ismp,gradThreshold,pwconst
      common  /order2/  ssw, quad, nolimiter

      data       xrp/1/, yrp/0/
      data  debug/.false./
c
c       ========================================================
c
c     # loop around boundary: compute pressure at boundary
c     # no RP in this version
c
c     # later will add curved boundary options
c
c       =======================================================
c

      k = iabs(nxtirr(lstgrd))
      do while (k .ne. 0) 
c
c     # march around the sides of this cell to find the irregular side
c
         do 20 kside=1,6
            if (poly(kside+2,1,k).eq.-11.) then
               x1 = poly(kside,1,k)
               y1 = poly(kside,2,k)
               x2 = poly(kside+1,1,k)
               y2 = poly(kside+1,2,k)
               go to 25 
            endif
 20      continue
 25      continue
c
c        # boundary segment face:
c        ------------------------
c
         ix0 = ixg(k)
         iy0 = iyg(k)
c     # compute (alf,beta) = unit normal to boundary pointing in.
         hsx1 = x2
         hsx2 = x1
         hsy1 = y2
         hsy2 = y1
         rlen = dsqrt((hsy1-hsy2)**2 + (hsx1-hsx2)**2)
         alf = (hsy1-hsy2)/rlen
         beta = (hsx2-hsx1)/rlen

c     
c     # compute boundary data  - for higher order schemes,
c     # q in conserved vars (at least for now) so need to find pressure
c     
         w1 = 0.5d0*(1-dsqrt(3.d0)/3.d0)
         w2 = 0.5d0*(1+dsqrt(3.d0)/3.d0)
         x0   = xcirr(k)
         y0   = ycirr(k)

         firreg(:,k) = 0.d0   ! initialize for accumulation at gauss points
         do 33 nn = 1,2

           if (nn .eq. 1) then
             bxpt = w1*hsx1+(1.d0-w1)*hsx2
             bypt = w1*hsy1+(1.d0-w1)*hsy2
           else
             bxpt = w2*hsx1+(1.d0-w2)*hsx2
             bypt = w2*hsy1+(1.d0-w2)*hsy2
           endif


           xdif = (bxpt-x0)
           ydif = (bypt-y0)

c          ##  JUST NEED PRESSURE AT BNDRY
c     
           call evalU(Uout,xdif,ydif,q,qx,qy,qxx,qxy,qyy,ix0,iy0,k,
     &                mitot,mjtot,nvar)
           Uoutvel = Uout(2)**2 + Uout(3)**3
           pr = .4d0*(Uout(4)-0.5d0*Uoutvel/Uout(1))

           firreg(2,k) = firreg(2,k) + 0.5d0*(  rlen*alf*pr   )
           firreg(3,k) = firreg(3,k) + 0.5d0*(  rlen*beta*pr  )

c ## FIX UP FOR CIRCULAR ARC, modify  rlen, return exact pressure
           theta2 = datan2(y2,x2)
           theta1 = datan2(y1,x1)
           theta = theta2 - theta1

           !on_bottom = ((x1*x1+x2*x2) .lt. 1.1d0)
           ! try this - based on sign of theta is on top
           ! because of ordering of pt1 and pt2
           if (theta .gt. 0) then
             rad = 1.d0
             pr = .71428571428571428d0
           else
             rad = 1.384d0
             pr = 2.84310930207085d0
           endif
           pr = 10.d0  ! for fake test problem

 33     continue

        if (exactCircle) then
          ! but need abs since arclength always positive
          ! (unless later is mitigated by alf,beta
          firreg(2,k) = rlenalf(k)*pr
          firreg(3,k) = rlenbeta(k)*pr
        endif

        k = iabs(nxtirr(k))
      end do


 120  continue

      return
      end      
