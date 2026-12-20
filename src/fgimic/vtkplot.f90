!
! Write VTK ImageData XML files
!
module vtkplot_module
    use globals_module
    use settings_module
    use grid_class
    use ISO_FORTRAN_ENV

    implicit none


contains
    ! ImageData maps local grid indices to Cartesian coordinates as
    ! origin + Direction * (Spacing * index). The vectors are the columns
    ! of basv, while VTK stores the matrix in row-major order.
    subroutine image_geometry(grid, origin, step, direction)
        type(grid_t), intent(in) :: grid
        real(DP), dimension(3), intent(out) :: origin, step
        character(*), intent(out) :: direction
        real(DP), parameter :: identity(3,3) = reshape( &
            [1.d0,0.d0,0.d0, 0.d0,1.d0,0.d0, 0.d0,0.d0,1.d0], [3,3])
        integer :: i

        origin = gridpoint(grid,1,1,1)
        direction = ''
        if (any(abs(grid%basv-identity) > 1.d-14)) then
            write(direction,'(a,9es25.16,a)') ' Direction="', transpose(grid%basv), '"'
        end if
        do i=1,3
            if (grid%npts(i) > 1) then
                step(i) = grid%gdata(i)%pts(2) - grid%gdata(i)%pts(1)
            else
                ! No displacement on this axis. Keep the legacy header
                ! for Cartesian grids and a nonsingular map for tilted planes.
                step(i) = merge(1.d0, 0.d0, len_trim(direction) > 0)
            end if
        end do
    end subroutine

    subroutine write_vtk_imagedata(fname, grid, pdata)
        character(*), intent(in) :: fname
        type(grid_t) :: grid
        real(DP), dimension(:,:,:) :: pdata

        integer(I4) :: i,j,k,l, fd
        integer(I4), dimension(3) :: npts
        real(DP), dimension(3) :: qmin, step
        character(256) :: direction

        if (.not.settings%vti_ascii) then
            call write_vtk_imagedata_binary(fname, grid, pdata)
            return
        end if

        call getfd(fd)
        open(fd, file=trim(fname), form='formatted', status='unknown')

        call get_grid_size(grid, npts(1), npts(2), npts(3))


        call image_geometry(grid, qmin, step, direction)

        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, *) '<VTKFile type="ImageData" ', &
            'version="0.1" byte_order="LittleEndian">'
        write(fd, *) '  <ImageData WholeExtent="', &
            0, npts(1)-1, &
            0, npts(2)-1, &
            0, npts(3)-1, &
            '" Origin="', qmin(1), qmin(2),qmin(3), '" Spacing="', &
            step(1), step(2), step(3), '"'//trim(direction)//'>'
        write(fd, *) '  <Piece Extent="', &
            0, npts(1)-1, &
            0, npts(2)-1, &
            0, npts(3)-1, &
            '">'
        write(fd, *) '  <PointData Scalars="scalars">'
        write(fd, *) '  <DataArray Name="scalars" type="Float64" ', &
            'NumberOfComponents="1" Format="ascii">'

        l=0
        !do i=1,npts(1)
        !    do j=1,npts(2)
        !        do k=1,npts(3)
        ! otherwise discrepancy with geometry when visualizing
        ! both - density and molecular geometry
        do k=1,npts(3)
            do j=1,npts(2)
                do i=1,npts(1)
                    write(fd,'(e14.6)',advance='no') pdata(i,j,k)
                    if (mod(l,4) == 0) write(fd,*)
                    l=l+1
                end do
            end do
        end do
        write(fd, *)
        write(fd, *) '   </DataArray>'
        write(fd, *) '   </PointData>'

!        write(fd, *) '   <CellData Scalaras="foo">'
!        write(fd, *) '   </CellData>'

        write(fd, *) '   </Piece>'
        write(fd, *) '   </ImageData>'
        write(fd, *) '</VTKFile>'

        call closefd(fd)
    end subroutine

    subroutine write_vtk_vector_imagedata(fname, grid, pdata)
        character(*), intent(in) :: fname
        type(grid_t) :: grid
        real(DP), dimension(:,:,:,:) :: pdata

        integer(I4) :: i,j,k,l, fd
        integer(I4), dimension(3) :: npts
        real(DP), dimension(3) :: qmin, step
        character(256) :: direction
        real(DP) :: avg_x, avg_y, avg_z
        real(DP) :: norm

        if (.not.settings%vti_ascii) then
            call write_vtk_vector_imagedata_binary(fname, grid, pdata)
            return
        end if

        call getfd(fd)
        open(fd, file=trim(fname), form='formatted', status='unknown')

        call get_grid_size(grid, npts(1), npts(2), npts(3))
        call image_geometry(grid, qmin, step, direction)

        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, *) '<VTKFile type="ImageData" ', &
            'version="0.1" byte_order="LittleEndian">'
        write(fd, *) '  <ImageData WholeExtent="', &
            0, npts(1)-1, &
            0, npts(2)-1, &
            0, npts(3)-1, &
            '" Origin="', qmin(1), qmin(2),qmin(3), '" Spacing="', &
            step(1), step(2), step(3), '"'//trim(direction)//'>'
        write(fd, *) '  <Piece Extent="', &
            0, npts(1)-1, &
            0, npts(2)-1, &
            0, npts(3)-1, &
            '">'
            ! structure of vtk image data file
            ! <VTKFile type=" ImageData" ...>
            !<ImageData WholeExtent=" x1 x2 y1 y2 z1 z2"
            !Origin=" x0 y0 z0" Spacing=" dx dy dz">
            !<Piece Extent=" x1 x2 y1 y2 z1 z2">
            !<PointData>...</ PointData>
            !<CellData>...</ CellData>
            !</ Piece>
            !</ ImageData>
            !</ VTKFile>


        write(fd, *) '  <PointData Scalars="scalars">'
        ! data name data type nocomp format
        write(fd, *) '  <DataArray Name="vectors" type="Float64" ', &
            'NumberOfComponents="3" Format="ascii">'

        l=0
        ! note there is another loop structure for jvec!!!!
        !do i=1,npts(1)
        !    do j=1,npts(2)
        !        do k=1,npts(3)
        do k=1,npts(3)
            do j=1,npts(2)
                do i=1,npts(1)
                    !write(fd,'(e14.6)',advance='no') pdata(i,j,k,1:3)
                    !do idx = 1, 3
                      !write(fd,'(e14.6)', advance='no') pdata(i,j,k,idx)
                      !write(fd,'(e14.6)',advance='no') pdata(i,j,k,idx)
                      !if (mod(l,4) == 0) write(fd,*)
                      !l=l+1
                    !end do
                    !l=l+1
                    write(fd,'(3e14.6)') pdata(i,j,k,1), pdata(i,j,k,2), pdata(i,j,k,3)
                end do
            end do
        end do
        write(fd, *)
        write(fd, *) '   </DataArray>'
        write(fd, *) '   </PointData>'

        write(fd, *) '   <CellData Scalars="foo">'

        ! Assign the norm of the current vector to each cell.
        ! A cell is a volume which is---for ImageData---implicitly defined as little cubes and bounded by eight points,
        ! so we average the current vectors of the eight adjacent points, and take the norm of the result.
        ! In the special case of a cube of zero-thickness, cells are not volumes but rather areas, so we average over four vectors.
        ! https://lorensen.github.io/VTKExamples/site/VTKFileFormats/#imagedata
        if(npts(1) > 1 .and. npts(2) > 1 .and. npts(3) > 1) then
            do k=1,npts(3)-1
                do j=1,npts(2)-1
                    do i=1,npts(1)-1
                        avg_x = (pdata(i,j,k,1) + pdata(i+1,j,k,1) + pdata(i,j+1,k,1) + pdata(i,j,k+1,1) &
                              + pdata(i+1,j+1,k,1) + pdata(i+1,j,k+1,1) + pdata(i,j+1,k+1,1) + pdata(i+1,j+1,k+1,1))/8.0
                        avg_y = (pdata(i,j,k,2) + pdata(i+1,j,k,2) + pdata(i,j+1,k,2) + pdata(i,j,k+1,2) &
                              + pdata(i+1,j+1,k,2) + pdata(i+1,j,k+1,2) + pdata(i,j+1,k+1,2) + pdata(i+1,j+1,k+1,2))/8.0
                        avg_z = (pdata(i,j,k,3) + pdata(i+1,j,k,3) + pdata(i,j+1,k,3) + pdata(i,j,k+1,3) &
                              + pdata(i+1,j+1,k,3) + pdata(i+1,j,k+1,3) + pdata(i,j+1,k+1,3) + pdata(i+1,j+1,k+1,3))/8.0
                        norm = sqrt( avg_x**2 + avg_y**2 + avg_z**2 )
                        write(fd,'(e14.6)') norm
                    end do
                end do
            end do
        else if(npts(1) > 1 .and. npts(2) > 1 .and. npts(3) == 1) then
            k=1
            do j=1,npts(2)-1
                do i=1,npts(1)-1
                    avg_x = (pdata(i,j,k,1) + pdata(i+1,j,k,1) + pdata(i,j+1,k,1) + pdata(i+1,j+1,k,1))/4.0
                    avg_y = (pdata(i,j,k,2) + pdata(i+1,j,k,2) + pdata(i,j+1,k,2) + pdata(i+1,j+1,k,2))/4.0
                    avg_z = (pdata(i,j,k,3) + pdata(i+1,j,k,3) + pdata(i,j+1,k,3) + pdata(i+1,j+1,k,3))/4.0
                    norm = sqrt( avg_x**2 + avg_y**2 + avg_z**2 )
                    write(fd,'(e14.6)') norm
                end do
            end do
        else if(npts(1) > 1 .and. npts(2) == 1 .and. npts(3) > 1) then
            j=1
            do k=1,npts(3)-1
                do i=1,npts(1)-1
                    avg_x = (pdata(i,j,k,1) + pdata(i+1,j,k,1) + pdata(i,j,k+1,1) + pdata(i+1,j,k+1,1))/4.0
                    avg_y = (pdata(i,j,k,2) + pdata(i+1,j,k,2) + pdata(i,j,k+1,2) + pdata(i+1,j,k+1,2))/4.0
                    avg_z = (pdata(i,j,k,3) + pdata(i+1,j,k,3) + pdata(i,j,k+1,3) + pdata(i+1,j,k+1,3))/4.0
                    norm = sqrt( avg_x**2 + avg_y**2 + avg_z**2 )
                    write(fd,'(e14.6)') norm
                end do
            end do
        else if(npts(1) == 1 .and. npts(2) > 1 .and. npts(3) > 1) then
            i=1
            do k=1,npts(3)-1
                do j=1,npts(2)-1
                    avg_x = (pdata(i,j,k,1) + pdata(i,j+1,k,1) + pdata(i,j,k+1,1) + pdata(i,j+1,k+1,1))/4.0
                    avg_y = (pdata(i,j,k,2) + pdata(i,j+1,k,2) + pdata(i,j,k+1,2) + pdata(i,j+1,k+1,2))/4.0
                    avg_z = (pdata(i,j,k,3) + pdata(i,j+1,k,3) + pdata(i,j,k+1,3) + pdata(i,j+1,k+1,3))/4.0
                    norm = sqrt( avg_x**2 + avg_y**2 + avg_z**2 )
                    write(fd,'(e14.6)') norm
                end do
            end do
        end if

        write(fd, *) '   </CellData>'

        write(fd, *) '   </Piece>'
        write(fd, *) '   </ImageData>'
        write(fd, *) '</VTKFile>'

        call closefd(fd)
    end subroutine

    ! The binary files: the XML header, then the numbers as Float32 in one
    ! raw appended block. Each array in the block is its length in bytes
    ! (eight bytes, so that arrays above 4 GB work) followed by the values,
    ! x running fastest.

    ! Open fname and write the header down to <Piece>
    subroutine open_vtk_imagedata_binary(fd, fname, grid, npts)
        integer(I4), intent(out) :: fd
        character(*), intent(in) :: fname
        type(grid_t) :: grid
        integer(I4), dimension(3), intent(out) :: npts

        integer(I4) :: one
        integer(int8), dimension(4) :: bytes
        real(DP), dimension(3) :: qmin, step
        character(256) :: direction
        character(16) :: byte_order
        character(64) :: extent
        character(768) :: buf

        call get_grid_size(grid, npts(1), npts(2), npts(3))
        call image_geometry(grid, qmin, step, direction)

        one = 1
        bytes = transfer(one, bytes)
        if (bytes(1) == 1) then
            byte_order = 'LittleEndian'
        else
            byte_order = 'BigEndian'
        end if

        call getfd(fd)
        open(fd, file=trim(fname), access='stream', form='unformatted', &
            status='replace')

        write(extent, '(5(i0,1x),i0)') 0, npts(1)-1, 0, npts(2)-1, 0, npts(3)-1
        call put(fd, '<?xml version="1.0"?>')
        call put(fd, '<VTKFile type="ImageData" version="1.0" byte_order="' // &
            trim(byte_order) // '" header_type="UInt64">')
        write(buf, '(5a,3es25.16,a,3es25.16,a)') &
            '  <ImageData WholeExtent="', trim(extent), '"', ' ', 'Origin="', &
            qmin, '" Spacing="', step, '"'//trim(direction)//'>'
        call put(fd, trim(buf))
        call put(fd, '    <Piece Extent="' // trim(extent) // '">')
    end subroutine

    ! One line of the header
    subroutine put(fd, line)
        integer(I4), intent(in) :: fd
        character(*), intent(in) :: line

        write(fd) line, new_line('a')
    end subroutine

    ! The <DataArray> element of an array that starts offset bytes into the
    ! appended block
    subroutine put_dataarray(fd, name, ncomp, offset)
        integer(I4), intent(in) :: fd
        character(*), intent(in) :: name
        integer(I4), intent(in) :: ncomp
        integer(int64), intent(in) :: offset

        character(256) :: buf

        write(buf, '(3a,i0,a,i0,a)') '        <DataArray Name="', name, &
            '" type="Float32" NumberOfComponents="', ncomp, &
            '" format="appended" offset="', offset, '"/>'
        call put(fd, trim(buf))
    end subroutine

    subroutine write_vtk_imagedata_binary(fname, grid, pdata)
        character(*), intent(in) :: fname
        type(grid_t) :: grid
        real(DP), dimension(:,:,:) :: pdata

        integer(I4) :: k, fd
        integer(I4), dimension(3) :: npts
        integer(int64) :: nbytes
        real(real32), allocatable :: buf(:,:)

        call open_vtk_imagedata_binary(fd, fname, grid, npts)
        call put(fd, '      <PointData Scalars="scalars">')
        call put_dataarray(fd, 'scalars', 1, 0_int64)
        call put(fd, '      </PointData>')
        call put(fd, '    </Piece>')
        call put(fd, '  </ImageData>')
        call put(fd, '  <AppendedData encoding="raw">')
        write(fd) '_'

        nbytes = 4_int64*npts(1)*npts(2)*npts(3)
        write(fd) nbytes
        allocate(buf(npts(1),npts(2)))
        do k=1,npts(3)
            buf = real(pdata(1:npts(1),1:npts(2),k), real32)
            write(fd) buf
        end do
        deallocate(buf)

        call put(fd, '')
        call put(fd, '  </AppendedData>')
        call put(fd, '</VTKFile>')
        call closefd(fd)
    end subroutine

    subroutine write_vtk_vector_imagedata_binary(fname, grid, pdata)
        character(*), intent(in) :: fname
        type(grid_t) :: grid
        real(DP), dimension(:,:,:,:) :: pdata

        integer(I4) :: i, j, k, c, fd
        integer(I4), dimension(3) :: npts, ncell, d
        integer(int64) :: nbytes, cbytes
        real(DP), dimension(3) :: avg
        real(real32), allocatable :: buf(:,:,:), cbuf(:,:)

        call open_vtk_imagedata_binary(fd, fname, grid, npts)

        ! A cell is bounded by eight points, or by four if the grid is a
        ! plane; along a direction with a single point it has no extent.
        ncell = max(npts - 1, 1)
        d = min(npts - 1, 1)
        nbytes = 12_int64*npts(1)*npts(2)*npts(3)
        cbytes = 4_int64*ncell(1)*ncell(2)*ncell(3)

        call put(fd, '      <PointData Vectors="vectors">')
        call put_dataarray(fd, 'vectors', 3, 0_int64)
        call put(fd, '      </PointData>')
        call put(fd, '      <CellData Scalars="norm">')
        call put_dataarray(fd, 'norm', 1, nbytes + 8_int64)
        call put(fd, '      </CellData>')
        call put(fd, '    </Piece>')
        call put(fd, '  </ImageData>')
        call put(fd, '  <AppendedData encoding="raw">')
        write(fd) '_'

        allocate(buf(3,npts(1),npts(2)))
        write(fd) nbytes
        do k=1,npts(3)
            do j=1,npts(2)
                do i=1,npts(1)
                    buf(:,i,j) = real(pdata(i,j,k,1:3), real32)
                end do
            end do
            write(fd) buf
        end do
        deallocate(buf)

        ! The norm of the current averaged over the corners of each cell
        allocate(cbuf(ncell(1),ncell(2)))
        write(fd) cbytes
        do k=1,ncell(3)
            do j=1,ncell(2)
                do i=1,ncell(1)
                    do c=1,3
                        avg(c) = sum(pdata(i:i+d(1),j:j+d(2),k:k+d(3),c)) / &
                            ((d(1)+1)*(d(2)+1)*(d(3)+1))
                    end do
                    cbuf(i,j) = real(sqrt(sum(avg**2)), real32)
                end do
            end do
            write(fd) cbuf
        end do
        deallocate(cbuf)

        call put(fd, '')
        call put(fd, '  </AppendedData>')
        call put(fd, '</VTKFile>')
        call closefd(fd)
    end subroutine


    ! The .vtu files: values at the points of a tetrahedral mesh. Binary by
    ! default (Advanced.vtu_format), in the same layout as the binary .vti
    ! files: the XML header, then one raw appended block in which each array
    ! is its length in bytes (eight bytes) followed by the values. Points and
    ! values are Float32, connectivity and offsets Int32, cell types UInt8.
    !
    ! grid: point coordinates (3, npoints)
    ! cells: the four 1-based point numbers of each tetrahedron (4, ncells)

    ! one vector array "vectors" (npoints, 3)
    subroutine write_vtk_vector_unstructuredgrid(fname, grid, pdata, cells)
        character(*), intent(in)   :: fname
        real(real64), intent(in)   :: grid(:, :)
        real(real64), intent(in)   :: pdata(:, :)
        integer(int32), intent(in) :: cells(:, :)

        character(16), dimension(1) :: names

        names(1) = 'vectors'
        call write_vtu(fname, grid, names, 3, pdata, cells)
    end subroutine

    ! one scalar array "scalars" (npoints)
    subroutine write_vtk_scalar_unstructuredgrid(fname, grid, pdata, cells)
        character(*), intent(in)   :: fname
        real(real64), intent(in)   :: grid(:, :)
        real(real64), intent(in)   :: pdata(:)
        integer(int32), intent(in) :: cells(:, :)

        character(16), dimension(1) :: names

        names(1) = 'scalars'
        call write_vtu(fname, grid, names, 1, reshape(pdata, (/size(pdata), 1/)), cells)
    end subroutine

    ! several named scalar arrays: column k of pdata (npoints, narrays) is
    ! the array names(k)
    subroutine write_vtk_scalars_unstructuredgrid(fname, grid, names, pdata, cells)
        character(*), intent(in)   :: fname
        real(real64), intent(in)   :: grid(:, :)
        character(*), intent(in)   :: names(:)
        real(real64), intent(in)   :: pdata(:, :)
        integer(int32), intent(in) :: cells(:, :)

        call write_vtu(fname, grid, names, 1, pdata, cells)
    end subroutine

    ! size(names) arrays of ncomp components each; the components of array
    ! k are the columns (k-1)*ncomp+1 .. k*ncomp of pdata
    subroutine write_vtu(fname, grid, names, ncomp, pdata, cells)
        character(*), intent(in)   :: fname
        real(real64), intent(in)   :: grid(:, :)
        character(*), intent(in)   :: names(:)
        integer(I4), intent(in)    :: ncomp
        real(real64), intent(in)   :: pdata(:, :)
        integer(int32), intent(in) :: cells(:, :)

        if (settings%vtu_ascii) then
            call write_vtu_ascii(fname, grid, names, ncomp, pdata, cells)
        else
            call write_vtu_binary(fname, grid, names, ncomp, pdata, cells)
        end if
    end subroutine

    subroutine write_vtu_binary(fname, grid, names, ncomp, pdata, cells)
        character(*), intent(in)   :: fname
        real(real64), intent(in)   :: grid(:, :)
        character(*), intent(in)   :: names(:)
        integer(I4), intent(in)    :: ncomp
        real(real64), intent(in)   :: pdata(:, :)
        integer(int32), intent(in) :: cells(:, :)

        integer(I4) :: fd, one, k, p, c
        integer(int8), dimension(4) :: bytes
        integer(int64) :: npoints, ncells, offset, nbytes
        character(16) :: byte_order
        character(512) :: buf
        real(real32), allocatable :: rbuf(:,:)
        integer(int32), allocatable :: ibuf(:,:), obuf(:)
        integer(int8), allocatable :: tbuf(:)

        npoints = size(grid, 2)
        ncells = size(cells, 2)

        one = 1
        bytes = transfer(one, bytes)
        if (bytes(1) == 1) then
            byte_order = 'LittleEndian'
        else
            byte_order = 'BigEndian'
        end if

        call getfd(fd)
        open(fd, file=trim(fname), access='stream', form='unformatted', &
            status='replace')
        call put(fd, '<?xml version="1.0"?>')
        call put(fd, '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="' // &
            trim(byte_order) // '" header_type="UInt64">')
        call put(fd, '  <UnstructuredGrid>')
        write(buf, '(a,i0,a,i0,a)') '    <Piece NumberOfPoints="', npoints, &
            '" NumberOfCells="', ncells, '">'
        call put(fd, trim(buf))

        ! the arrays in the order they follow in the appended block
        offset = 0
        if (ncomp == 3) then
            call put(fd, '      <PointData Vectors="' // trim(names(1)) // '">')
        else
            call put(fd, '      <PointData Scalars="' // trim(names(1)) // '">')
        end if
        nbytes = 4_int64*ncomp*npoints
        do k=1,size(names)
            call put_vtu_dataarray(fd, trim(names(k)), 'Float32', ncomp, offset)
            offset = offset + 8 + nbytes
        end do
        call put(fd, '      </PointData>')
        call put(fd, '      <Points>')
        call put_vtu_dataarray(fd, '', 'Float32', 3, offset)
        offset = offset + 8 + 12_int64*npoints
        call put(fd, '      </Points>')
        call put(fd, '      <Cells>')
        call put_vtu_dataarray(fd, 'connectivity', 'Int32', 1, offset)
        offset = offset + 8 + 16_int64*ncells
        call put_vtu_dataarray(fd, 'offsets', 'Int32', 1, offset)
        offset = offset + 8 + 4_int64*ncells
        call put_vtu_dataarray(fd, 'types', 'UInt8', 1, offset)
        call put(fd, '      </Cells>')
        call put(fd, '    </Piece>')
        call put(fd, '  </UnstructuredGrid>')
        call put(fd, '  <AppendedData encoding="raw">')
        write(fd) '_'

        allocate(rbuf(ncomp, npoints))
        do k=1,size(names)
            do p=1,npoints
                rbuf(:,p) = real(pdata(p,(k-1)*ncomp+1:k*ncomp), real32)
            end do
            write(fd) nbytes
            write(fd) rbuf
        end do
        deallocate(rbuf)

        allocate(rbuf(3, npoints))
        rbuf = real(grid(1:3,1:npoints), real32)
        write(fd) 12_int64*npoints
        write(fd) rbuf
        deallocate(rbuf)

        ! point numbers from 0
        allocate(ibuf(4, ncells))
        ibuf = cells(1:4,1:ncells) - 1
        write(fd) 16_int64*ncells
        write(fd) ibuf
        deallocate(ibuf)

        ! the end of each cell in the connectivity
        allocate(obuf(ncells))
        do c=1,ncells
            obuf(c) = 4*c
        end do
        write(fd) 4_int64*ncells
        write(fd) obuf
        deallocate(obuf)

        ! tetrahedra are type 10
        allocate(tbuf(ncells))
        tbuf = 10_int8
        write(fd) 1_int64*ncells
        write(fd) tbuf
        deallocate(tbuf)

        call put(fd, '')
        call put(fd, '  </AppendedData>')
        call put(fd, '</VTKFile>')
        call closefd(fd)
    end subroutine

    ! <DataArray> of an array that starts offset bytes into the appended
    ! block; no Name attribute when name is empty
    subroutine put_vtu_dataarray(fd, name, typ, ncomp, offset)
        integer(I4), intent(in) :: fd
        character(*), intent(in) :: name, typ
        integer(I4), intent(in) :: ncomp
        integer(int64), intent(in) :: offset

        character(256) :: buf

        if (len(name) > 0) then
            write(buf, '(5a,i0,a,i0,a)') '        <DataArray Name="', name, &
                '" type="', typ, '" NumberOfComponents="', ncomp, &
                '" format="appended" offset="', offset, '"/>'
        else
            write(buf, '(3a,i0,a,i0,a)') '        <DataArray type="', typ, &
                '" NumberOfComponents="', ncomp, &
                '" format="appended" offset="', offset, '"/>'
        end if
        call put(fd, trim(buf))
    end subroutine

    ! the text layout: values in Float64, coordinates in Float32
    ! https://lorensen.github.io/VTKExamples/site/VTKFileFormats/#unstructuredgrid
    subroutine write_vtu_ascii(fname, grid, names, ncomp, pdata, cells)
        character(*), intent(in)   :: fname
        real(real64), intent(in)   :: grid(:, :)
        character(*), intent(in)   :: names(:)
        integer(I4), intent(in)    :: ncomp
        real(real64), intent(in)   :: pdata(:, :)
        integer(int32), intent(in) :: cells(:, :)

        integer(int32) :: fd
        integer(int32) :: p, c, k
        integer(int32) :: npoints, ncells
        character(256) :: buf

        npoints = size(grid, 2)
        ncells = size(cells, 2)

        call getfd(fd)
        open(fd, file=trim(fname), form='formatted', status='unknown')

        write(fd, '(a)') '<?xml version="1.0"?>'
        write(fd, '(a)') '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">'
        write(fd, '(a)') '  <UnstructuredGrid>'
        write(fd, '(a, i10, a, i10, a)') '    <Piece NumberOfPoints="', npoints, '" NumberOfCells="', ncells, '">'
        write(fd, '(a)') '      <Points>'
        write(fd, '(a)') '        <DataArray type="Float32" NumberOfComponents="3" Format="ascii">'
        do p=1, npoints ! loop over points, write coords
            write(fd, '(a, 3e20.10)') '        ', grid(1,p), grid(2,p), grid(3,p)
        end do
        write(fd, '(a)') '        </DataArray>'
        write(fd, '(a)') '      </Points>'
        if (ncomp == 3) then
            write(fd, '(a)') '      <PointData Scalars="scalars">'
        else
            write(fd, '(a)') '      <PointData Scalars="' // trim(names(1)) // '">'
        end if
        do k=1, size(names)
            write(buf, '(3a,i0,a)') '        <DataArray Name="', trim(names(k)), &
                '" type="Float64" NumberOfComponents="', ncomp, '" Format="ascii">'
            write(fd, '(a)') trim(buf)
            if (ncomp == 3) then
                do p=1, npoints
                    write(fd, '(a, 3e20.10)') '        ', pdata(p,3*k-2), pdata(p,3*k-1), pdata(p,3*k)
                end do
            else
                do p=1, npoints
                    write(fd, '(a, e20.10)') '        ', pdata(p,k)
                end do
            end if
            write(fd, '(a)') '        </DataArray>'
        end do
        write(fd, '(a)') '      </PointData>'
        write(fd, '(a)') '      <Cells>'
        write(fd, '(a)') '        <DataArray type="Int32" Name="connectivity" Format="ascii">'
        do c=1, ncells ! loop over cells, print node indices (base 0)
            write(fd, '(a, 4i10)') '        ', cells(1,c)-1, cells(2,c)-1, cells(3,c)-1, cells(4,c)-1
        end do
        write(fd, '(a)') '        </DataArray>'
        write(fd, '(a)') '        <DataArray type="Int32" Name="offsets" Format="ascii">'
        write(fd, '(a)', advance="no") '        '
        do c=1, ncells ! the index of the last element of each tetrahedron (base 1)
            write(fd, '(i10)', advance="no") 4*c
        end do
        write(fd, '(a)') ''
        write(fd, '(a)') '        </DataArray>'
        write(fd, '(a)') '        <DataArray type="Int32" Name="types" Format="ascii">'
        write(fd, '(a)', advance="no") '        '
        do c=1, ncells ! tetrahedra have type 10
            write(fd, '(i5)', advance="no") 10
        end do
        write(fd, '(a)') ''
        write(fd, '(a)') '        </DataArray>'
        write(fd, '(a)') '      </Cells>'
        write(fd, '(a)') '      <CellData Scalars="foo">'
        write(fd, '(a)', advance="no") '        '
        do c=1, ncells
            write(fd, '(f4.1)', advance="no") 0.0
        end do
        write(fd, '(a)') ''
        write(fd, '(a)') '      </CellData>'
        write(fd, '(a)') '    </Piece>'
        write(fd, '(a)') '  </UnstructuredGrid>'
        write(fd, '(a)') '</VTKFile>'

        call closefd(fd)
    end subroutine

end module
