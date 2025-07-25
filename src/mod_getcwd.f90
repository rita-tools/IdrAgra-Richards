module mod_getcwd
    use iso_c_binding
    implicit none
    interface
        function c_getcwd(buf, size) bind(C, name="getcwd")
            import :: c_char, c_int, c_ptr
            type(c_ptr) :: c_getcwd
            character(c_char), dimension(*), intent(out) :: buf
            integer(c_int), value :: size
        end function c_getcwd
    end interface
contains

    function get_cwd() result(path)
        use iso_c_binding
        implicit none
        character(len=1024) :: path
        character(kind=c_char), dimension(1024) :: cbuf
        type(c_ptr) :: cptr
        integer :: i

        cptr = c_getcwd(cbuf, 1024_c_int)

        if (.not. c_associated(cptr)) then
            path = 'ERROR: getcwd failed'
        else
            ! Convert C char array to Fortran string
            do i = 1, size(cbuf)
                if (cbuf(i) == c_null_char) exit
                path(i:i) = transfer(cbuf(i), 'a')
            end do
            if (i <= len(path)) path(i:) = ' '
        end if
    end function get_cwd

end module mod_getcwd