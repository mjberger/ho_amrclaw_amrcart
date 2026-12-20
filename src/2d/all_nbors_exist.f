c
c ----------------------------------------------------------
c
      logical function all_nbors_exist(i,j,nco,irr,lstgrd,mitot,mjtot)

      dimension irr(mitot,mjtot)
     
      all_nbors_exist = .false.  ! initialize

      ! check if index out of bounds
      if (j-nco .lt. 1 .or. j+nco .gt. mjtot .or. 
     &    i-nco .lt. 1 .or. i+nco .gt. mitot) return

      ! check for regular stencil
      do joff = j-nco, j+nco
      do ioff = i-nco, i+nco
        k = irr(ioff,joff)
        if (k .eq. -1) return
        if (k .ne. lstgrd) return
      end do
      end do

      all_nbors_exist = .true. ! if made it to here
      return
      end
c
c ----------------------------------------------------------
c
      logical function all_nbors_exist2(i,j,irr,lstgrd,mitot,mjtot)

      dimension irr(mitot,mjtot)

      all_nbors_exist2 = .false.  ! initialize

      ! check if index out of bounds - then can't work
      if (j-2 .lt. 1 .or. j+2 .gt. mjtot .or. 
     &    i-2 .lt. 1 .or. i+2 .gt. mitot) return

      ! check for regular stencil in irregular  pattern
      do ioff = i-2, i+2
        k = irr(ioff,j)
        if (k .eq. -1) return
        if (k .ne. lstgrd) return
      end do

      do joff = j-2, j+2
        k = irr(i,joff)
        if (k .eq. -1) return
        if (k .ne. lstgrd) return
      end do

      ! finally check corner pts needed for xy deriv
      ! dont have to check if solid since would have returned above
      !  finding cut cell, next to solid cell
      do joff = j-1, j+1, 2
      do ioff = i-1, i+1, 2
        if (irr(ioff,joff) .ne. lstgrd) return
      end do
      end do

      all_nbors_exist2 = .true. ! if made it to here
      return
      end
