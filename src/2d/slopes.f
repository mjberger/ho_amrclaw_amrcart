c
c ---------------------------------------------------------------------
c
       subroutine slopes(qca,qp,qx,qy,qxx,qxy,qyy,mitot,mjtot,irr,
     &                    lstgrd,lwidth,hx,hy,xlow,ylow,mptr,nvar,
     &                    iir,jjr,istage,lowOrder) 

      use amr_module

      implicit double precision(a-h,o-z)
      logical lowOrder
      include "cuserdt.i"

!    qca is for cell average

      dimension qca(nvar,mitot,mjtot),qx(nvar,mitot,mjtot),
     &          qy(nvar,mitot,mjtot),irr(mitot,mjtot)
      dimension qxx(nvar,mitot,mjtot), qyy(nvar,mitot,mjtot)
      dimension qxy(nvar,mitot,mjtot)
      dimension qp(nvar,mitot,mjtot)
      dimension iir(mitot,mjtot),jjr(mitot,mjtot)

      ! driver routine to call the correct gradient routine

      ! first call slope routines for regular cells
      ! iregSlopes = 1  AG routine using 5-by-5 nhood
      !             2  my original routine (from amrcart-amrclaw) uses 3 by 3
      !             3  my new higher order convert to ptwise routine
      !             4  central slopes (and mc limiter if limiting on)  
      !                as in FV 2nd order case. Takes prim vars, passed in
      if (iregSlopes .eq. 4) then
         call reg_slopes1(qp,qx,qy,mitot,mjtot,irr,
     &                lstgrd,lwidth,hx,hy,xlow,ylow,mptr,nvar,istage)
      else if (lowOrder) then  !  ireg=2  icut=1 or 2
         call reg_slopes(qp,qx,qy,qxx,qxy,qyy,mitot,mjtot,irr,
     &                lstgrd,lwidth,hx,hy,xlow,ylow,mptr,nvar,istage)
      else if (iregSlopes .eq. 2 .and. icutSlopes.eq. 4) then
         ! work in conserved vars
         call reg_slopes(qca,qx,qy,qxx,qxy,qyy,mitot,mjtot,irr,
     &                lstgrd,lwidth,hx,hy,xlow,ylow,mptr,nvar,istage)
      else ! iregSlopes=3 higher order quad., 1 dim 2nd derivs. linear term uses 5 cells
         call reg_slopes3(qca,qx,qy,qxx,qxy,qyy,mitot,mjtot,irr,
     &                lstgrd,lwidth,hx,hy,xlow,ylow,mptr,nvar,
     &                istage)
      endif


      ! (use for both cut cell gradients and merge nhood gradients)
      ! icutSlopes =     
      !  0 = no gradient
      !  1 = first order accurate gradients  (2 terms in least squares)
      !  2 = pointwise quadratic gradients (5 terms in least squares)
      !  3 = cellwise average  quadratic gradients (5 terms in least squares)
      !  4 = cellwise average  quads using Andrews iir approach             
      !  5 = higher order cell avg quadratic
      !  6 = higher order ptwise cubic,  to go with reg_slopes3


      if (icutSlopes .eq. 1 .or. icutSlopes .eq. 2) then
         call qslopesPtQuad2(qp,qx,qy,qxx,qxy,qyy,mitot,mjtot,irr,
     &                       lstgrd,lwidth,
     &                       hx,hy,xlow,ylow,mptr,nvar)
      else if (icutSlopes .eq. 3) then
         call qslopesCellAvgQuad(qca,qx,qy,qxx,qxy,qyy,mitot,mjtot,irr,
     &                       lstgrd,lwidth,hx,hy,xlow,ylow,mptr,nvar,
     &                       istage)
      else if (icutSlopes .eq. 4) then
         call qslopesQuadWithIIR(qca,qx,qy,qxx,qxy,qyy,mitot,mjtot,irr,
     &                       lstgrd,lwidth,hx,hy,xlow,ylow,mptr,nvar,
     &                       iir,jjr,istage)
      else if (icutSlopes .eq. 5) then
         call qslopes3_intAvg(qca,qx,qy,qxx,qxy,qyy,mitot,mjtot,irr,
     &                       lstgrd,lwidth,hx,hy,xlow,ylow,mptr,nvar,
     &                       iir,jjr,istage)
      endif

      if (limitTile .eq. 1) then ! BJ limiter
          call limitCellBJ(qca,qx,qy,mitot,mjtot,irr,nvar,hx,hy,
     &                     lwidth,lstgrd,xlow,ylow)
      endif

      return
      end
