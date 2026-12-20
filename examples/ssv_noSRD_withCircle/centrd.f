c
c ---------------------------------------------------------------
c
      subroutine centrd(p,xc,yc,area)
      implicit double precision (a-h,o-z)
      dimension p(10,2)
      dimension xcen(10),ycen(10),subar(10)
      include "cuserdt.i"
c
c     # Compute the centroid (xc,yc) of the polygon p.  Also returns
c     # the area.
c
      epsar = 1d-7
      npieces = 0  ! keep count so dont rely on loop index
      x0 = p(1,1)
      y0 = p(1,2)
      do 100 i=3,10
         if (p(i+1,1) .eq. -11) then
           if (i.eq.3) then
             write(6,*) 'degenerate polygon in centrd'
             stop
             endif
           go to 200
           endif
c
c        # Compute centroid of triangle with vertices 1, i-1, and i
c
         x1 = p(i-1,1)
         y1 = p(i-1,2)
         x2 = p(i,1)
         y2 = p(i,2)
         xcen(i) = (x1+x2+x0)/3.d0
         ycen(i) = (y1+y2+y0)/3.d0
         npieces = npieces + 1
c
c        # compute area:
c 
         subar(i) = 0.5d0 * ((y0+y1)*(x1-x0) + (y1+y2)*(x2-x1)
     &                     + (y2+y0)*(x0-x2))

         if (exactCircle .and. p(i+2,1) .eq. -11) then
            ! make one more piece for circular segment
            theta2 = datan2(y0,x0)
            theta1 = datan2(y2,x2)
            theta = theta2 - theta1
            halftheta = 0.5d0*theta
            ! area of big triangle puts in 0,0 for center point
            arBigTri = 0.5d0*abs(x0*y2-x2*y0)
            arSector = 0.5d0*rad**2 * abs(theta)
            areaDif = arSector - arBigTri
            if (theta .lt. 0) then
               rad = 1.384d0
            else
               rad = 1.d0
            endif
            ! rotate centroid on x axis to actual location
            ! through angle phi
            phi = 0.5d0*(theta1+theta2)

            if (rad > 1.1d0) then
               subar(3+npieces) = areaDif
               d = rad*cos(halftheta)
               dcent = (4.d0*rad*sin(halftheta)**3) /
     &                 (3.d0*theta-sin(theta)) - d
               xcen(3+npieces) = cos(phi) * dcent
               ycen(3+npieces) = sin(phi) * dcent
            else
               subar(3+npieces) = - areaDif
               d = rad*cos(halftheta)
               dcent = (4.d0*rad*sin(halftheta)**3) /
     &                 (3.d0*theta-sin(theta)) - d
               xcen(3+npieces) = cos(phi) * dcent
               ycen(3+npieces) = sin(phi) * dcent
            endif

         endif
c
  100    continue
      write(6,*) 'error in centrd:  too many vertices'
      stop
c
  200 continue
c
c     # take weighted average of triangle centroids to find centroid
c     # of polygon:
c
      area = 0.d0
      xc = 0.d0
      yc = 0.d0
      do 220 j=3,3+npieces
         area = area + subar(j)
         xc = xc + subar(j)*xcen(j)
         yc = yc + subar(j)*ycen(j)
  220    continue

      if (dabs(area) .le. 1.d-16) then
          xc = x0
          yc = y0
        else
          xc = xc/area
          yc = yc/area
        endif
c     
      return
      end
