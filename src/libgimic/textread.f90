!
! Fast reading of long text files with one number per line (XDENS).
!
! The file is read in blocks of whole lines, and the lines of a block are
! converted by all OpenMP threads. The numbers are the same as those of
!
!     read(unit,*) x(i)
!
! to the last bit: both leave the conversion to strtod() of the C library.
! Only the plain layout is handled: every line is blank or holds exactly one
! number. On anything else (several numbers on a line, "3*0.0", text, too few
! numbers) textread_next() returns ok=.false., and the caller is expected to
! start over with a list-directed read, which knows all of Fortran's rules.
!
module textread_module
    use kinds_module
    use, intrinsic :: iso_c_binding, only: c_char, c_ptr, c_double, &
        c_null_char, c_null_ptr, c_loc
    use, intrinsic :: iso_fortran_env, only: int64
!$  use omp_lib
    implicit none

    public textread_t, textread_open, textread_next, textread_close
    public textread_more
    private

    integer(int64), parameter :: BLOCK_SIZE=16777216_int64 ! bytes
    integer, parameter :: MAXTOK=63       ! longest number, in characters
    character(c_char), parameter :: LF=achar(10), CR=achar(13), TAB=achar(9)

    type textread_t
        private
        integer :: fd=-1
        integer(int64) :: left=0          ! bytes of the file not yet read
        integer(int64) :: pos=1           ! first character not yet used
        integer(int64) :: last=0          ! last character in buf
        character(c_char), dimension(:), allocatable :: buf
    end type

    interface
        function c_strtod(str, endptr) bind(c, name='strtod') result(r)
            import :: c_ptr, c_double
            type(c_ptr), value :: str, endptr
            real(c_double) :: r
        end function
    end interface
contains
    subroutine textread_open(this, fname, ok)
        type(textread_t), intent(inout) :: this
        character(*), intent(in) :: fname
        logical, intent(out) :: ok

        integer :: ios

        ok=.false.
        open(newunit=this%fd, file=fname, status='old', action='read', &
            access='stream', form='unformatted', iostat=ios)
        if (ios /= 0) then
            this%fd=-1
            return
        end if
        ! not a regular file (a pipe, say): the size is not known
        inquire(unit=this%fd, size=this%left, iostat=ios)
        if (ios /= 0 .or. this%left <= 0) then
            call textread_close(this)
            return
        end if
        this%pos=1
        this%last=0
        allocate(this%buf(min(BLOCK_SIZE, this%left+1)))
        ok=.true.
    end subroutine

    subroutine textread_close(this)
        type(textread_t), intent(inout) :: this

        if (this%fd /= -1) close(this%fd)
        this%fd=-1
        this%left=0
        if (allocated(this%buf)) deallocate(this%buf)
    end subroutine

    ! the next n numbers of the file
    subroutine textread_next(this, n, x, ok)
        type(textread_t), intent(inout) :: this
        integer(int64), intent(in) :: n
        real(DP), dimension(n), intent(out) :: x
        logical, intent(out) :: ok

        integer(int64) :: i, eol

        i=0
        ok=.true.
        do while (i < n)
            eol=last_eol(this)
            if (eol < this%pos) then
                call refill(this, ok)
                if (.not.ok) return
                cycle
            end if
            call convert(this, eol, n, x, i, ok)
            if (.not.ok) return
        end do
    end subroutine

    ! is there anything but blank space after what has been read?
    function textread_more(this) result(more)
        type(textread_t), intent(inout) :: this
        logical :: more

        integer(int64) :: i
        logical :: ok

        more=.false.
        do
            do i=this%pos, this%last
                if (this%buf(i) /= LF .and. this%buf(i) /= CR .and. &
                    this%buf(i) /= TAB .and. this%buf(i) /= ' ') then
                    more=.true.
                    return
                end if
            end do
            this%pos=this%last+1
            call refill(this, ok)
            if (.not.ok) return
        end do
    end function

    ! position of the last line end among the unused characters, or 0
    function last_eol(this) result(r)
        type(textread_t), intent(in) :: this
        integer(int64) :: r

        do r=this%last, this%pos, -1
            if (this%buf(r) == LF) return
        end do
        r=0
    end function

    ! move the incomplete last line to the front and read on behind it
    subroutine refill(this, ok)
        type(textread_t), intent(inout) :: this
        logical, intent(out) :: ok

        integer(int64) :: i, keep, n
        integer :: ios

        ok=.false.
        keep=this%last-this%pos+1
        do i=1, keep
            this%buf(i)=this%buf(this%pos+i-1)
        end do
        this%pos=1
        this%last=keep
        ! one character is left free for the line end added below
        n=min(size(this%buf, kind=int64)-1-keep, this%left)
        if (n <= 0) return   ! end of file, or a line as long as the buffer
        read(this%fd, iostat=ios) this%buf(keep+1:keep+n)
        if (ios /= 0) return
        this%left=this%left-n
        this%last=keep+n
        if (this%left == 0 .and. this%buf(this%last) /= LF) then
            this%last=this%last+1
            this%buf(this%last)=LF
        end if
        ok=.true.
    end subroutine

    ! convert the lines up to the line end at eol, but no more than needed to
    ! fill x; m is the number of elements of x already filled
    subroutine convert(this, eol, n, x, m, ok)
        type(textread_t), intent(inout) :: this
        integer(int64), intent(in) :: eol, n
        real(DP), dimension(n), intent(inout) :: x
        integer(int64), intent(inout) :: m
        logical, intent(out) :: ok

        integer(int64), dimension(:), allocatable :: first, cnt
        integer(int64) :: i, j, k, newpos, total
        integer :: t, nt
        logical :: good, all_good

        nt=1
!$      nt=omp_get_max_threads()
        ! less than about 64 kB per thread is not worth it
        nt=int(min(int(nt, int64), 1+(eol-this%pos)/65536))

        ! piece t is first(t):first(t+1)-1, and holds whole lines
        allocate(first(nt+1), cnt(nt))
        first(1)=this%pos
        first(nt+1)=eol+1
        do t=2, nt
            i=max(first(t-1), this%pos+(eol-this%pos+1)/nt*(t-1))
            do while (i <= eol)
                if (this%buf(i) == LF) exit
                i=i+1
            end do
            first(t)=min(i+1, eol+1)
        end do

        ! numbers in each piece, to know where in x its first one goes
        !$omp parallel do schedule(static,1) num_threads(nt) private(i,j,k)
        do t=1, nt
            k=0
            i=first(t)
            do while (i < first(t+1))
                j=line_end(this%buf, i)
                if (.not.blank(this%buf, i, j)) k=k+1
                i=j+1
            end do
            cnt(t)=k
        end do
        !$omp end parallel do
        total=sum(cnt)
        do t=nt, 1, -1
            cnt(t)=m+sum(cnt(1:t-1))
        end do

        all_good=.true.
        newpos=eol+1
        !$omp parallel do schedule(static,1) num_threads(nt) &
        !$omp private(i,j,k,good) reduction(.and.:all_good) reduction(min:newpos)
        do t=1, nt
            k=cnt(t)
            i=first(t)
            do while (i < first(t+1) .and. k < n)
                j=line_end(this%buf, i)
                if (.not.blank(this%buf, i, j)) then
                    k=k+1
                    call number(this%buf, i, j, x(k), good)
                    if (.not.good) then
                        all_good=.false.
                        exit
                    end if
                    if (k == n) newpos=min(newpos, j+1)
                end if
                i=j+1
            end do
        end do
        !$omp end parallel do

        ok=all_good
        m=min(n, m+total)
        this%pos=newpos
    end subroutine

    ! position of the line end at or behind i; there always is one
    pure function line_end(buf, i) result(j)
        character(c_char), dimension(:), intent(in) :: buf
        integer(int64), intent(in) :: i
        integer(int64) :: j

        j=i
        do while (buf(j) /= LF)
            j=j+1
        end do
    end function

    pure function is_space(c) result(r)
        character(c_char), intent(in) :: c
        logical :: r

        r=(c == ' ' .or. c == TAB .or. c == CR)
    end function

    ! nothing but white space in the line i:j-1
    pure function blank(buf, i, j) result(r)
        character(c_char), dimension(:), intent(in) :: buf
        integer(int64), intent(in) :: i, j
        logical :: r

        integer(int64) :: k

        r=.false.
        do k=i, j-1
            if (.not.is_space(buf(k))) return
        end do
        r=.true.
    end function

    ! the one number in the line i:j-1:  [+-]digits[.digits][(E|D)[+-]digits]
    subroutine number(buf, i, j, x, ok)
        character(c_char), dimension(:), intent(in) :: buf
        integer(int64), intent(in) :: i, j
        real(DP), intent(out) :: x
        logical, intent(out) :: ok

        character(c_char), dimension(MAXTOK+1), target :: tok
        integer(int64) :: a, b
        integer :: k, l, nd

        x=0.d0
        ok=.false.
        a=i
        do while (is_space(buf(a)))
            a=a+1
        end do
        b=j-1
        do while (is_space(buf(b)))
            b=b-1
        end do
        if (b-a+1 > MAXTOK) return
        l=int(b-a+1)
        tok(1:l)=buf(a:b)
        tok(l+1)=c_null_char

        k=1
        if (tok(k) == '+' .or. tok(k) == '-') k=k+1
        nd=0
        call digits(tok, k, nd)
        if (tok(k) == '.') then
            k=k+1
            call digits(tok, k, nd)
        end if
        if (nd == 0) return
        if (k <= l) then
            if (scan(tok(k), 'EeDd') == 0) return
            tok(k)='E'
            k=k+1
            if (tok(k) == '+' .or. tok(k) == '-') k=k+1
            nd=0
            call digits(tok, k, nd)
            if (nd == 0 .or. k <= l) return
        end if
        x=c_strtod(c_loc(tok), c_null_ptr)
        ! a number too large for double precision: let Fortran complain
        ok=(abs(x) <= huge(x))
    end subroutine

    ! skip the digits from tok(k) on and add their number to nd
    pure subroutine digits(tok, k, nd)
        character(c_char), dimension(:), intent(in) :: tok
        integer, intent(inout) :: k, nd

        do while (tok(k) >= '0' .and. tok(k) <= '9')
            k=k+1
            nd=nd+1
        end do
    end subroutine
end module
