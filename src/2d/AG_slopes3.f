

       do 735 i = 1, mitot
       do 735 j = 1, mjtot
            kirr = irr(i,j)
            if(inuf(i,j) .eq. 1 .or. kirr .eq. -1) cycle
            if(kirr .eq. lstgrd) then
                x0 = xlow + (i-.5d0)*hx
                y0 = ylow + (j-.5d0)*hy
            else
                x0 = xcirr(kirr)
                y0 = ycirr(kirr)
            endif


      a = 0.d0
      ata = 0.d0
      rhs = 0.d0

            do 7334 ioff = -iir(i,j),iir(i,j)
            do 7334 joff = -jjr(i,j),jjr(i,j)
                if (.not. IS_REAL(i+ioff,j+joff)) go to 7334
                koff = irr(i+ioff,j+joff)
                if (koff .eq. -1) go to 7334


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
                 a(6) = -dcubicshifts(1,kirr)
                 a(7) = -dcubicshifts(2,kirr)
                 a(8) = -dcubicshifts(3,kirr)
                 a(9) = -dcubicshifts(4,kirr)

                 if(koff .ne. lstgrd) then
                   arr = ar(koff)
                   ivert = 1
                   do 720 while (poly(ivert+1,1,koff) .ne. -11.)
                     ivert = ivert + 1
  720               continue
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
                
                 endif

          idx1 = 1
          do 721 it = 1, itri ! for each  triangle
            idx2 = it + 1
            idx3 = it + 2

            x1 = poly(idx1,1,koff)
            y1 = poly(idx1,2,koff)

            x2 = poly(idx2,1,koff)
            y2 = poly(idx2,2,koff)

            x3 = poly(idx3,1,koff)
            y3 = poly(idx3,2,koff)

            artri = area(x1, x2, x3, y1, y2, y3)

            do 722 itq = 1,ntriquad
                xval = x1 * rtri(itq) + x2 * stri(itq)
     .              +  x3 * (1.d0-rtri(itq)-stri(itq))
                yval = y1 * rtri(itq) + y2 * stri(itq)
     .              +  y3 * (1.d0-rtri(itq)-stri(itq))

                a(3) = a(3) + (artri/arr) * wtri(itq) *( (xval-x0)**2)
     .                                                / (hx**2)

                a(4) = a(4) + (artri/arr) * wtri(itq) *( (xval-x0)/hx )
     .                                                *( (yval-y0)/hy )

                a(5) = a(5) + (artri/arr) * wtri(itq) *( (yval-y0)**2 )
     .                                                / (hy**2)

      a(6) = a(6) + (artri/arr) * wtri(itq) *( (xval-x0)**3 )/ (hx**3)
      a(7) = a(7) + (artri/arr) * wtri(itq) *( (yval-y0)*(xval-x0)**2 )
     .                                                   / (hy * hx**2)
      a(8) = a(8) + (artri/arr) * wtri(itq) *((xval-x0)*(yval-y0)**2)
     .                                        / (hx*hy**2)
      a(9) = a(9) + (artri/arr) * wtri(itq) *( (yval-y0)**3 )/ (hy**3)

  722        continue ! for each quadrature point on each triangle
  721      continue ! for each triangle

            do ii = 1,9
            do jj = 1,9
                ata(ii,jj) = ata(ii,jj) + a(ii)*a(jj)
            enddo

                rhs(ii,:) = rhs(ii,:)
     .                      + a(ii) * (qp(i+ioff,j+joff,:) - qp(i,j,:))
            enddo

 7334         continue


      ! SOLVE THE NORMAL EQUATIONS.
        call cholesky(9, 9, ata, G)

        do mm = 1, nvar
            call solve(9,9, G, rhs(:,mm))
                qyyy(i,j,mm) = 6.d0*rhs(9,mm)/(hy**3)
                qxyy(i,j,mm) = 2.d0*rhs(8,mm)/(hx*hy**2)
                qxxy(i,j,mm) = 2.d0*rhs(7,mm)/(hy*hx**2)
                qxxx(i,j,mm) = 6.d0*rhs(6,mm)/(hx**3)
                qyy(i,j,mm) =  2.d0*rhs(5,mm)/(hy**2)
                qxy(i,j,mm) =  rhs(4,mm)/(hx*hy)
                qxx(i,j,mm) =  2.d0*rhs(3,mm)/(hx**2)
                qy(i,j,mm)  =  rhs(2,mm)/hy
                qx(i,j,mm)  =  rhs(1,mm)/hx

        enddo


 735    continue
      end subroutine
