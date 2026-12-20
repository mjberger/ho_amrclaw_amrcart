c
c -------------------------------------------------------------------
c
       subroutine cons2prim(q,qp,mitot,mjtot,nvar,qx,qy,qxx,qxy,qyy,
     &                   irr,lstgrd,xlowWithGhost,ylowWithGhost,dx,dy)
c
c      for higher order method get ptwise values by evaluating
c      poly at cell centroid, then convert to prim
c
       use amr_module
       implicit double precision(a-h,o-z)

       dimension q(nvar,mitot,mjtot),qp(nvar,mitot,mjtot)
       dimension qx(nvar,mitot,mjtot),qy(nvar,mitot,mjtot)
       dimension qxx(nvar,mitot,mjtot),qxy(nvar,mitot,mjtot)
       dimension qyy(nvar,mitot,mjtot)
       dimension irr(mitot,mjtot)
       dimension pt(nvar)
       dimension fakeStatePrim(4)
       data fakeStatePrim/1.d0,0.d0,0.d0,1.d0/

       include "cuserdt.i"
c
       do  j = 1, mjtot
       do  i = 1, mitot
          k = irr(i,j)
          if (k .eq. -1) then
            qp(:,i,j) = fakeStatePrim
            cycle
          endif
          if (k .eq. lstgrd) then
              xcen = xlowWithGhost + (i-0.5d0)*dx
              ycen = ylowWithGhost + (j-0.5d0)*dy
          else 
            xcen = xcirr(k)
            ycen = ycirr(k)
          endif
          dxp = 0.d0  ! want poly at centroid, so dist to centroid is 0
          dyp = 0.d0
          call evalU(pt,dxp,dyp,q,qx,qy,qxx,qxy,qyy,i,j,k,
     &               mitot,mjtot,nvar)
           
          ! in 3rd order case, pointwise val differs by laplacian from cell average
          qp(1,i,j) = pt(1)
c         qp(:,i,j) = pt(:,i,j) - hxsq/24.d0*qxx(:,i,j) 
c    &                         - hysq/24.d0*qyy(:,i,j)
          qp(2,i,j) = pt(2)/pt(1)
          qp(3,i,j) = pt(3)/pt(1)
          velsq = qp(2,i,j)**2 + qp(3,i,j)**2
          qp(4,i,j) = gamma1*(pt(4)-.5d0*pt(1)*velsq)

       end do
       end do
c
       return
       end
