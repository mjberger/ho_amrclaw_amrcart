c
c-----------------------------------------------------------------------
c
       subroutine estdt(val,valold,irr,mitot,mjtot,nvar,dx,dy,dtgrid,
     1                  lwidth,aux,naux)
c
       use amr_module, only : rinfinity
       implicit double precision (a-h, o-z)
       dimension val(nvar,mitot,mjtot), irr(mitot,mjtot)
       dimension valold(nvar,mitot,mjtot)
       include "cuserdt.i"
       common /RKmethod/ coeff(5),mstage


       rhodifmax = 0.d0

       ! using mstage as a proxy for muscl scheme
       ! mstage = 1 for muscl. not stable for RK, where mstage >=2
          dt = rinfinity
          do j = lwidth+1, mjtot-lwidth
          do i = lwidth+1, mitot-lwidth
             if (irr(i,j) .ne. -1) then
                rho  = val(1,i,j)
                u   = val(2,i,j)/rho
                v   = val(3,i,j)/rho
                etot  = val(4,i,j)
                velsq  = (u*u+v*v)
                p    = gamma1*(etot-.5d0*rho*velsq)
                c    = dsqrt(gamma*p/rho)
                sp1 = abs(u)+c
                sp2 = abs(v)+c
                dtx = cflcart*dx/sp1
                dty = cflcart*dy/sp2
                !dtgrid = max(dtgrid, (sp1/dx + sp2/dy))
                dt= min(dt, dtx,dty)
                if (abs(valold(1,i,j)-val(1,i,j)) .gt. rhodifmax) then
                  rhodifmax =  abs(valold(1,i,j)-val(1,i,j))
                  imax = i 
                  jmax = j
                endif
             endif
          end do
          end do
          dtgrid = dt
c
c      write(*,*) "setting dt = ",dtgrid
       write(*,*)" rhodifmax ",rhodifmax,' at i,j= ',imax,jmax

       return
       end
