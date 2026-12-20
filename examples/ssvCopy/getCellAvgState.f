c
c
c     =====================================================
       subroutine getCellAvgState(meqn,xlow,ylow,
     &                   dx,dy,qij,lstgrd,kirr,i,j,time)
c     =====================================================
c
c     # Set initial conditions for q.
c     # rotated channel problem
c     # i,j in 1, mitot coordinates
c     # xlow,ylow includes ghost cells
c     # return qij in conserved variables
c
       use amr_module
       implicit double precision (a-h,o-z)
       include "quadrature.i"
       include "cuserdt.i"

       dimension qij(meqn),state(meqn)
       dimension fakeState(4)
       integer kirr
       logical lowOrder, isCut
       data fakestate/0.5d0,0.d0,0.d0,2.5d0/

c
       ! if lowOrder od usual finite volume approch of ptwise vals
       lowOrder = (iregSlopes .ne. 3 .and. icutSlopes .le. 2)

       if (kirr .eq. -1) then
             qij = fakeState
             return
       endif

       if (lowOrder) then
         if (kirr .eq. lstgrd) then
            xcen = xlow + (i-0.5d0)*dx
            ycen = ylow + (j-0.5d0)*dy
         else
            xcen = xcirr(kirr)
            ycen = ycirr(kirr)
         endif
         call ssvInit(xcen,ycen,qij,time)
         return
       endif

       ! higher order method has to integrated pointwise vals to get
       ! cell average val. break into tris to do it.
       isCut  = .true.
       if (kirr .eq. lstgrd) then
           ! put in poly to evaluate the subtriangles
          call makep(poly(1,1,lstgrd),i,j,xlow,ylow,dx,dy)
          isCut = .false.
       endif
       arr = ar(kirr)

        !LOOP over tris in poly to compute cell avg
       ivert = 3  ! first tri uses verts 1,2,3
       ntriquad = 3 ! num quadrature pts in each triangle 
       qij = 0.d0
       arTriSum = 0.d0
       !write(*,*)" getCellAvg: cell ",i,j
       do while (poly(ivert+1,1,kirr) .ne. -11)
         call setVerts(poly(1,1,kirr),artri,x1,y1,x2,y2,x3,y3,ivert,
     &                 i,j,isCut)
         arTriSum = arTriSum + artri
         do itq = 1, ntriquad
            xval = x1 * rtri(itq) + x2 * stri(itq)
     &           +  x3 * (1.d0-rtri(itq)-stri(itq))
            yval = y1 * rtri(itq) + y2 * stri(itq)
     &           +  y3 * (1.d0-rtri(itq)-stri(itq))
            call ssvInit(xval,yval,state,time)
            qij(:) = qij(:) + (artri/arr)*wtri(itq) * state(:)
         end do
         ivert = ivert + 1  ! next tri is verts 1 3 4
       end do

c      write(*,100) arTriSum, arr,arr-arTriSum
c100   format(" triangle sum ",e15.7, " cut cell area ",e15.7,
c    &        " dif ",e15.7)
       return
       end
