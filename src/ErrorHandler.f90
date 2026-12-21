module m_error_handler
  use m_global, only: log
  use m_vstringlist, only: t_vstringlist
  implicit none
!-------------------------------------------------------------------------------------------------!
  ! Module variables
  type(t_vstringlist)              :: warnings                 ! Not yet written to the log
  character(5)                     :: warning_phase = 'INPUT'  ! INPUT, then RUN once input warnings are written

!-------------------------------------------------------------------------------------------------!

  contains

!-------------------------------------------------------------------------------------------------!
  subroutine early_exit()
    implicit none

    call write_warnings()  ! They may help explain the error
    write(*,'(2x,a)') 'Texture2Par Early Termination.'
    call log%write_line('Texture2Par Early Termination')
    call log%close_file()
    error stop
    
  end subroutine early_exit
    
!-------------------------------------------------------------------------------------------------!
  
  subroutine normal_exit()
    implicit none
    
    write(*,*)  ! blank
    write(*,'(2x,a)') 'Texture2Par Normal Termination.'
    call log%write_line('Texture2Par Normal Termination')
    call log%close_file()
    ! TODO write total run time
    
  end subroutine normal_exit
  
!-------------------------------------------------------------------------------------------------!
  
  subroutine error_handler(err,filename,opt_msg)
    implicit none
    integer, intent(in)              :: err
    character(*),intent(in),optional :: filename
    character(*),intent(in),optional :: opt_msg
    character(200)                   :: err_msg
    
    ! Start message
    err_msg = "Error -"
    
    ! All available errors
    select case(err)
      case(0) ! Not an error
        ! Important to cover all your bases :)
        return ! Returns with no error
      case(1) ! Generic Input Error
        err_msg = trim(err_msg) // " Invalid Input -"
      case(2) ! Missing Data Error
        err_msg = trim(err_msg) // " Missing Required Data -"
      case(3) ! Invalid data, unable to convert
        err_msg = trim(err_msg) // " Data Format/Conversion Failure -"
      case(4) ! Interpolation error... an error that happened during interpolation
        err_msg = trim(err_msg) // " Interpolator Error -"
      case(9) ! Internal Error ("my bad")
        err_msg = trim(err_msg) // " Internal Error -"
      case DEFAULT
        write(*,*) "An unknown error has occured. Please contact the developer: lelands@sspa.com"
    end select
    
    ! Add optional stuff
    if (present(opt_msg)) then
      err_msg = trim(err_msg) //" "// trim(opt_msg) // "."
    end if
    if (present(filename)) then
      err_msg = trim(err_msg) // " File: " // trim(filename)
    end if
    
    ! Write the error
    write(*,'(a)') err_msg
    call log%write_line(err_msg, blank_start=1)
    
    ! Call early_exit handler
    call early_exit()
  
  end subroutine error_handler
  
!-------------------------------------------------------------------------------------------------!
  
  subroutine warning_handler(warning)
    use m_vstringlist, only: vstrlist_append
    implicit none
    character(*), intent(in)         :: warning
    
    call vstrlist_append(warnings, warning)
  
  end subroutine warning_handler

!-------------------------------------------------------------------------------------------------!

  subroutine write_warnings()
    ! Writes the warnings collected so far to the log, then empties the list. The first call
    ! (after input is read) writes INPUT WARNINGS, later calls write RUN WARNINGS.
    use m_vstring, only: t_vstring, vstring_length, vstring_cast
    use m_vstringlist, only: vstrlist_exists, vstrlist_length, vstrlist_index, vstrlist_new, vstrlist_free
    implicit none
    type(t_vstring)                  :: warning
    character(:), allocatable        :: line
    integer                          :: i

    if (.not. vstrlist_exists(warnings)) return

    if (vstrlist_length(warnings) > 0) then
      call log%write_line('--- '//trim(warning_phase)//' WARNINGS ---', blank_start=1)
      do i=1, vstrlist_length(warnings)
        warning = vstrlist_index(warnings, i)
        allocate(character(vstring_length(warning)) :: line)
        call vstring_cast(warning, line)
        call log%write_line(line)
        deallocate(line)
      end do
      call log%write_line('') ! blank

      ! Start over
      call vstrlist_free(warnings)
      call vstrlist_new(warnings)
    end if

    warning_phase = 'RUN'

  end subroutine write_warnings

!-------------------------------------------------------------------------------------------------!

end module m_error_handler