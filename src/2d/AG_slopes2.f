      subroutine slopes2(qp,qx,qy,qxx,qxy,qyy,
     .                   mitot,mjtot,irr,lstgrd,lwidth,
     .                   hx,hy,xlow,ylow,nvar)
       implicit double precision(a-h,o-z)
       dimension qp(mitot,mjtot,4),qx(mitot,mjtot,4),
     &           qy(mitot,mjtot,4),irr(mitot,mjtot)
       dimension qpr(4)
       dimension qxx(mitot,mjtot,4), qxy(mitot,mjtot,4),
     .           qyy(mitot,mjtot,4)
      logical IS_REAL
      IS_REAL(i,j) = (i > 0 .and. i < mitot+1 .and.
     .                j > 0 .and. j < mjtot+1)

      logical IS_GHOST
      IS_GHOST(i,j) = (i .le. lwidth .or. i .gt. mitot-lwidth .or.
     .                 j .le. lwidth .or. j .gt. mjtot-lwidth)
       dimension ata(9,9), rhs(9,nvar), a(9), g(9,9)
       dimension AA(9,9), rhsA(9,nvar)
       dimension b(9), w(9,nvar)
       dimension temprhs(5), tempata(5,5)
       common /userdt/ cfl,gamma,gamma1,xprob,yprob,alpha,Re,iprob,
     .                ismp,gradThreshold, ilts,ibc


       include "cirr.i"
       include "./quadrature.i"
       include "./reconinfo.i"

!       do 235 i = lwidth, mitot-lwidth+1
!       do 235 j = lwidth, mjtot-lwidth+1
       do 235 i = 1, mitot
       do 235 j = 1, mjtot
            if (ibc .eq. 1 .and. IS_GHOST(i,j)) go to 235

            kirr = irr(i,j)
            if(inuf(i,j) .eq. 1 .or. kirr .eq. -1) cycle
            if(kirr .eq. lstgrd) then
                x0 = xlow + (dfloat(i)-.5d0)*hx
                y0 = ylow + (dfloat(j)-.5d0)*hy
            else
                x0 = xcirr(kirr)
                y0 = ycirr(kirr)
            endif


      a = 0.d0
      ata = 0.d0
      rhs = 0.d0

!            do 2394 mmoff = 1,3

            do 2334 ioff = -iir(i,j),iir(i,j)
            do 2334 joff = -jjr(i,j),jjr(i,j)
!                idxmax = max(abs(ioff),abs(joff))
!                if(idxmax .ne. mmoff) goto 2334
            if (.not. IS_REAL(i+ioff,j+joff)) go to 2334

                koff = irr(i+ioff,j+joff)
                if (koff .eq. -1) go to 2334

               ! skip ghost cells when using better BCs
               if(ibc .eq. 1 .and. IS_GHOST(i+ioff,j+joff))  go to 2334




                if(koff .eq. lstgrd) then
                    xoff = xlow + (dfloat(i+ioff)-.5d0)*hx
                    yoff = ylow + (dfloat(j+joff)-.5d0)*hy
                else
                    xoff = xcirr(koff)
                    yoff = ycirr(koff)
                endif

                deltax = xoff - x0
                deltay = yoff - y0

                a(1) = deltax/hx
                a(2) = deltay/hy


         ! load the offsets
         a(3) = -poly(8 ,1,kirr)
         a(4) = -poly(9 ,1,kirr)
         a(5) = -poly(10,1,kirr)



        if(koff .ne. lstgrd) then
          arr = ar(koff)
          ivert = 1
          do 220 while (poly(ivert+1,1,koff) .ne. -11.)
            ivert = ivert + 1
  220      continue
           itri = ivert - 3
        else
          arr = hx*hy
          itri = 2
          poly(1,1,koff) = xlow + (dfloat(i+ioff)-1.d0)*hx
          poly(1,2,koff) = ylow + (dfloat(j+joff)-1.d0)*hy

          poly(2,1,koff) = xlow + (dfloat(i+ioff)-0.d0)*hx
          poly(2,2,koff) = ylow + (dfloat(j+joff)-1.d0)*hy

          poly(3,1,koff) = xlow + (dfloat(i+ioff)-0.d0)*hx
          poly(3,2,koff) = ylow + (dfloat(j+joff)-0.d0)*hy

          poly(4,1,koff) = xlow + (dfloat(i+ioff)-1.d0)*hx
          poly(4,2,koff) = ylow + (dfloat(j+joff)-0.d0)*hy
        endif







          idx1 = 1
          do 221 it = 1, itri ! for each  triangle
            idx2 = it + 1
            idx3 = it + 2

            x1 = poly(idx1,1,koff)
            y1 = poly(idx1,2,koff)

            x2 = poly(idx2,1,koff)
            y2 = poly(idx2,2,koff)

            x3 = poly(idx3,1,koff)
            y3 = poly(idx3,2,koff)

            artri = area(x1, x2, x3, y1, y2, y3)

            do 222 itq = 1,ntriquad
                xval = x1 * rtri(itq) + x2 * stri(itq)
     .              +  x3 * (1.d0-rtri(itq)-stri(itq))
                yval = y1 * rtri(itq) + y2 * stri(itq)
     .              +  y3 * (1.d0-rtri(itq)-stri(itq))

               a(3) = a(3)
     .+ (artri/arr) * wtri(itq) *( ((xval-x0)/hx)**2.d0 )

                a(4) = a(4) + (artri/arr) * wtri(itq) *( (xval-x0)/hx )
     .                                                *( (yval-y0)/hy )

         a(5) = a(5) + (artri/arr) * wtri(itq) *( ((yval-y0)/hy)**2.d0 )

  222        continue ! for each quadrature point on each triangle
  221      continue ! for each triangle


            do ii = 1,5
            do jj = 1,5
                ata(ii,jj) = ata(ii,jj) + a(ii)*a(jj)
            enddo

                rhs(ii,:) = rhs(ii,:)
     .                      + a(ii) * (qp(i+ioff,j+joff,:) - qp(i,j,:))
            enddo

!            if( i .eq. 4 .and. j .eq. 23) then
!              print *,"4,23", qp(i+ioff,j+joff,1) - qp(i,j,1),qp(i,j,1)
!            endif
!            if( i .eq. 5 .and. j .eq. 23) then
!              print *,"5,23", qp(i+ioff,j+joff,1) - qp(i,j,1),qp(i,j,1)
!            endif


 2334         continue

!      if( i .eq. 4 .and. j .eq. 23) then
!      print *,""
!      temprhs(1:5) = rhs(1:5,1)
!      tempata(1:5, 1:5) = ata(1:5,1:5)
!      endif
!      if( i .eq. 5 .and. j .eq. 23) then
!      print *,"here"
!      temprhs(1) = rhs(1,1) + temprhs(1)
!      temprhs(2) = rhs(2,1) - temprhs(2)
!      temprhs(3) = rhs(3,1) - temprhs(3)
!      temprhs(4) = rhs(4,1) + temprhs(4)
!      temprhs(5) = rhs(5,1) - temprhs(5)
!
!      tempata = tempata - ata(1:5,1:5)
!      endif

      ! SOLVE THE NORMAL EQUATIONS.
             call cholesky(9, 5, ata, G)
             do mm = 1, nvar
                call solve(9,5,G,rhs(:,mm))

                qyy(i,j,mm) =  2.d0*rhs(5,mm)/(hy**2.d0)
                qxy(i,j,mm) =  rhs(4,mm)/(hx*hy)
                qxx(i,j,mm) =  2.d0*rhs(3,mm)/(hx**2.d0)
                qy(i,j,mm)  =  rhs(2,mm)/hy
                qx(i,j,mm)  =  rhs(1,mm)/hx


!                if(abs(qy(i,j,mm)) > 1e-10) then
!                print *,""
!                endif
            end do


 235    continue



      end subroutine

