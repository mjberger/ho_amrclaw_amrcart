c
c -------------------------------------------------------------
c
       subroutine setVerts(poly,artri,x1,y1,x2,y2,x3,y3,ivert,i,j,isCut)

       implicit double precision (a-h,o-z)
       dimension poly(10,2)
       logical isCut

       x1 = poly(1,1)
       y1 = poly(1,2)

       x2 = poly(ivert-1,1)
       y2 = poly(ivert-1,2)

       x3 = poly(ivert,1)
       y3 = poly(ivert,2)

       !artri = 0.5d0*((x2-x1) * (y3-y1) - (x3-x1) * (y2-y1) )
       artri = 0.5d0*((x2-x1)*(y1+y2)+(x3-x2)*(y2+y3)+(x1-x3)*(y3+y1))

!      ## if this is last siegment with curved bndry, adjust area of tri
       if (.not. isCut) go to 99   ! only adjust cut cells for circular arc
       if (poly(ivert+2,1) .ne. -11) go to 99  ! not the bndry segment

       theta2 = datan2(y3,x3)
       theta1 = datan2(y1,x1)
       theta = theta2 - theta1
       if (theta .lt. 0) then
          rad = 1.d0
       else
          rad = 1.384d0
       endif
       oldar = artri

       ! area of big triangle puts in 0,0 for center point
       arBigTri = 0.5d0*abs(x1*y3-x3*y1)
       arSector = 0.5d0*rad**2 * abs(theta)
       areaDif = arSector - arBigTri
       if (rad > 1.1d0) then
          artri = artri + areaDif
          !write(*,*)"top", i,j,oldar,artri,theta
       else
          artri = artri - areaDif
          !write(*,*) "bot",i,j,oldar,artri,theta
       endif

 99    return
       end


