module m_variogram_checks
!-------------------------------------------------------------------------------------------------!
! Warnings about variograms that are invalid, or that can't be confirmed as valid.
!
! Cokriging checks follow the linear model of coregionalization (LMC): every structure of a
! cross-variogram also appears in both direct variograms, and for each structure (and for the
! nuggets) the matrix of sills has no negative eigenvalues. Meeting the LMC guarantees a valid
! model. Not meeting it does not prove the model invalid, so messages say "is not valid" only
! for the conditions that every valid model must meet:
!   - the nugget matrix has no negative eigenvalues
!   - the matrix of total structured sills has no negative eigenvalues
!
! Everything here is a warning. Nothing stops the run.
!-------------------------------------------------------------------------------------------------!
  use m_vario, only: t_vgm
  use rotation, only: calc_rotmat
  implicit none
  private

  public :: check_direct_variogram
  public :: check_cokriging_variograms
  public :: needs_range_check
  public :: range_is_short

  ! t_vgm%itype values
  integer, parameter :: VGM_HOL = 3, VGM_GAU = 4, VGM_POW = 5, VGM_CIR = 6, VGM_LIN = 7
  character(3), parameter :: VGM_NAMES(7) = ["Sph","Exp","Hol","Gau","Pow","Cir","Lin"]

  real, parameter    :: SHAPE_TOL = 0.021      ! On squared ranges, so about 1% on ranges
  real, parameter    :: ANGLE_TOL = 1.0        ! Degrees
  real, parameter    :: SILL_TOL  = 1.0e-3     ! Relative; leaves room for rounded input
  integer, parameter :: MAX_TARGETS = 100      ! About how many range_is_short samples

  contains

!-------------------------------------------------------------------------------------------------!

  subroutine check_direct_variogram(vgm, name)
    ! Checks that only need the variogram itself. Lin and Pow depend on data spacing, see
    ! range_is_short
    implicit none
    type(t_vgm), intent(in)          :: vgm(:)    ! Structures
    character(*), intent(in)         :: name

    if (size(vgm) < 1) return

    ! libkriging stops on Hol in 3D, so only 2D needs a warning
    if (vgm(1)%ndim == 2 .and. any(vgm%itype == VGM_HOL)) then
      call warn_once("Variogram "//trim(name)//": Hol is only valid in 1D, not in 2D. "// &
                     "Kriging weights and variances may be unreliable.")
    end if

    if (vgm(1)%ndim == 3 .and. any(vgm%itype == VGM_CIR)) then
      call warn_once("Variogram "//trim(name)//": Cir is only valid in 1D and 2D, not in 3D. "// &
                     "Kriging weights and variances may be unreliable. Sph is the 3D equivalent.")
    end if

    if (all(vgm%itype == VGM_GAU) .and. vgm(1)%nugget <= 0.0) then
      call warn_once("Variogram "//trim(name)//": Gau with no nugget is valid but often "// &
                     "numerically unstable. A small nugget usually fixes this.")
    end if

  end subroutine check_direct_variogram

!-------------------------------------------------------------------------------------------------!

  subroutine check_cokriging_variograms(variograms, nstruct, vgm_index, names, suffix)
    ! Checks all variograms used together in one solve (one primary and its secondaries)
    implicit none
    type(t_vgm), intent(in)          :: variograms(:,:)   ! (structure, variogram)
    integer, intent(in)              :: nstruct(:)        ! (variogram)
    integer, intent(in)              :: vgm_index(:,:)    ! (variable, variable) -> variogram
    character(*), intent(in)         :: names(:)          ! (variable)
    character(*), intent(in)         :: suffix            ! e.g. " (HSU SAND)", or blank

    type(t_vgm), allocatable         :: shapes(:)
    real, allocatable                :: sills(:,:,:)      ! (variable, variable, shape)
    real, allocatable                :: total(:,:), nugget(:,:)
    integer                          :: i, j, s, k, vidx, nvar, nshapes
    logical                          :: shapes_ok, totals_ok, nuggets_ok, all_shapes_ok, all_sills_ok
    character(:), allocatable        :: pair, missing, all_names

    nvar = size(names)
    if (nvar < 2) return

    ! Sort all structures by shape
    allocate(shapes(nvar*nvar*size(variograms,1)))
    allocate(sills(nvar, nvar, size(shapes)), total(nvar,nvar), nugget(nvar,nvar))
    nshapes = 0
    sills  = 0.0
    nugget = 0.0
    do i=1, nvar
      do j=i, nvar
        vidx = vgm_index(i,j)
        do s=1, nstruct(vidx)
          do k=1, nshapes
            if (same_shape(variograms(s,vidx), shapes(k))) exit
          end do
          if (k > nshapes) then
            nshapes = k
            shapes(k) = variograms(s,vidx)
          end if
          sills(i,j,k) = sills(i,j,k) + variograms(s,vidx)%sill
          nugget(i,j)  = nugget(i,j)  + variograms(s,vidx)%nugget
        end do
        sills(j,i,:) = sills(i,j,:)
        nugget(j,i)  = nugget(i,j)
      end do
    end do
    total = sum(sills(:,:,1:nshapes), dim=3)

    shapes_ok  = .true.
    totals_ok  = .true.
    nuggets_ok = .true.
    all_sills_ok = .true.

    ! Pairs
    do i=1, nvar
      do j=i+1, nvar
        pair = "Cross-variogram "//trim(names(i))//":"//trim(names(j))//suffix

        ! Nuggets
        if (nugget(i,j) > 0.0 .and. (nugget(i,i) <= 0.0 .or. nugget(j,j) <= 0.0)) then
          nuggets_ok = .false.
          missing = trim(names(i))
          if (nugget(i,i) > 0.0) missing = trim(names(j))
          if (nugget(i,i) <= 0.0 .and. nugget(j,j) <= 0.0) missing = trim(names(i))//" and "//trim(names(j))
          call warn_once(pair//" is not valid: it has a nugget ("//num(nugget(i,j))//") but "//missing// &
                         " has none. The cross nugget must be zero.")
        else if (exceeds(nugget(i,j), nugget(i,i), nugget(j,j))) then
          nuggets_ok = .false.
          call warn_once(pair//" is not valid: its nugget ("//num(nugget(i,j))//") is too large for the "// &
                         "two direct nuggets. The limit is "//num(sqrt(nugget(i,i)*nugget(j,j)))//".")
        end if

        ! Total sills
        if (exceeds(total(i,j), total(i,i), total(j,j))) then
          totals_ok = .false.
          call warn_once(pair//" is not valid: its sill ("//num(total(i,j))//") is too large for the "// &
                         "two direct sills. The limit is "//num(sqrt(total(i,i)*total(j,j)))//".")
        end if

        ! Shapes, then sills by shape
        all_shapes_ok = .true.
        do k=1, nshapes
          if (sills(i,j,k) <= 0.0) cycle
          if (sills(i,i,k) > 0.0 .and. sills(j,j,k) > 0.0) cycle
          all_shapes_ok = .false.
          missing = trim(names(i))
          if (sills(i,i,k) > 0.0) missing = trim(names(j))
          if (sills(i,i,k) <= 0.0 .and. sills(j,j,k) <= 0.0) missing = trim(names(i))//" or "//trim(names(j))
          call warn_once(pair//": can't confirm this is valid. Its "//describe(shapes(k))// &
                         " has no match (same type, ranges, and angles) in "//missing//".")
        end do
        if (.not. all_shapes_ok) shapes_ok = .false.

        if (all_shapes_ok .and. .not. exceeds(total(i,j), total(i,i), total(j,j))) then
          do k=1, nshapes
            if (exceeds(sills(i,j,k), sills(i,i,k), sills(j,j,k))) then
              all_sills_ok = .false.
              call warn_once(pair//": can't confirm this is valid. The sill of its "//describe(shapes(k))// &
                             " ("//num(sills(i,j,k))//") is above the safe limit of "// &
                             num(sqrt(sills(i,i,k)*sills(j,j,k)))//".")
            end if
          end do
        end if
      end do
    end do

    ! Three or more variables: pairs can all pass and still not work together
    if (nvar < 3) return
    all_names = trim(names(1))
    do i=2, nvar
      all_names = all_names//", "//trim(names(i))
    end do
    all_names = "Variograms for "//all_names//suffix

    if (nuggets_ok) then
      if (.not. is_psd(nugget)) &
        call warn_once(all_names//" are not valid together: each pair of nuggets is fine, but the "// &
                       "full set isn't. Reduce the cross nuggets.")
    end if
    if (totals_ok) then
      if (.not. is_psd(total)) then
        call warn_once(all_names//" are not valid together: each pair of sills is fine, but the "// &
                       "full set isn't. Reduce the cross sills.")
      else if (shapes_ok .and. all_sills_ok) then
        do k=1, nshapes
          if (.not. is_psd(sills(:,:,k))) &
            call warn_once(all_names//": can't confirm these are valid together. Each pair is fine, "// &
                           "but the sills of the "//describe(shapes(k))//" aren't as a set.")
        end do
      end if
    end if

  end subroutine check_cokriging_variograms

!-------------------------------------------------------------------------------------------------!

  pure logical function needs_range_check(vgm)
    ! Lin and Pow are only valid in 2D/3D for points closer together than the range
    implicit none
    type(t_vgm), intent(in)          :: vgm(:)

    needs_range_check = any(vgm%itype == VGM_LIN .or. vgm%itype == VGM_POW)
  end function needs_range_check

!-------------------------------------------------------------------------------------------------!

  logical function range_is_short(vgm, coords, targets, nnear, max_distance, anisotropic_search)
    ! True if a Lin or Pow range is shorter than the distance between two data points that are
    ! used together. Looks at the points used for a sample of the targets.
    implicit none
    type(t_vgm), intent(in)          :: vgm(:)
    real, intent(in)                 :: coords(:,:)       ! Data (dimension, point)
    real, intent(in)                 :: targets(:,:)      ! Where estimates are made (dimension, point)
    integer, intent(in)              :: nnear             ! Points used per solve
    real, intent(in)                 :: max_distance      ! Search limit, <=0 when unlimited
    logical, intent(in)              :: anisotropic_search
    real                             :: search_mat(3,3), vgm_mat(3,3,size(vgm)), lag(3), dist
    real, allocatable                :: near_dist(:)
    integer, allocatable             :: near(:)
    integer                          :: ndim, i, j, k, s, slot, nfound, nkeep

    range_is_short = .false.
    ndim = size(coords, 1)
    nkeep = min(nnear, size(coords, 2))
    if (nkeep < 2) return

    search_mat = calc_rotmat(0.0, 0.0, 0.0, 1.0, 1.0)
    if (anisotropic_search) search_mat = range_matrix(vgm(1)) * vgm(1)%a_hmax
    do s=1, size(vgm)
      vgm_mat(:,:,s) = range_matrix(vgm(s))
    end do

    allocate(near_dist(nkeep), near(nkeep))
    lag = 0.0
    do i=1, size(targets, 2), max(1, size(targets, 2)/MAX_TARGETS)
      ! Nearest data points
      nfound = 0
      do j=1, size(coords, 2)
        lag(1:ndim) = coords(1:ndim,j) - targets(1:ndim,i)
        dist = norm2(matmul(search_mat, lag))
        if (max_distance > 0.0 .and. dist > max_distance) cycle
        if (nfound < nkeep) then
          nfound = nfound + 1
          slot = nfound
        else
          slot = maxloc(near_dist, dim=1)
          if (dist >= near_dist(slot)) cycle
        end if
        near_dist(slot) = dist
        near(slot) = j
      end do

      ! Distances between them, in ranges
      do s=1, size(vgm)
        if (.not. needs_range_check(vgm(s:s))) cycle
        do j=1, nfound
          do k=j+1, nfound
            lag(1:ndim) = coords(1:ndim,near(j)) - coords(1:ndim,near(k))
            if (norm2(matmul(vgm_mat(:,:,s), lag)) > 1.0) then
              range_is_short = .true.
              return
            end if
          end do
        end do
      end do
    end do
  end function range_is_short

!-------------------------------------------------------------------------------------------------!
! Helpers
!-------------------------------------------------------------------------------------------------!

  function range_matrix(vgm) result(mat)
    ! Turns a lag into a distance measured in ranges (1.0 = at the range)
    implicit none
    type(t_vgm), intent(in)          :: vgm
    real                             :: mat(3,3), ranges(3)

    ranges = safe_ranges(vgm)
    mat = calc_rotmat(vgm%ang1, vgm%ang2, vgm%ang3, ranges(1)/ranges(2), ranges(3)/ranges(2)) / ranges(2)
  end function range_matrix

!-------------------------------------------------------------------------------------------------!

  pure function safe_ranges(vgm) result(ranges)
    ! In the axis order of calc_rotmat (minor, major, vertical). The reader allows zeros.
    implicit none
    type(t_vgm), intent(in)          :: vgm
    real                             :: ranges(3)

    ranges = max([vgm%a_hmin, vgm%a_hmax, vgm%a_vert], 1.0e-10)
  end function safe_ranges

!-------------------------------------------------------------------------------------------------!

  logical function same_shape(a, b)
    ! Same type, ranges, and angles. Compares the ellipsoids instead of the angles themselves,
    ! so angles that change nothing (e.g. azimuth with equal horizontal ranges) are ignored.
    implicit none
    type(t_vgm), intent(in)          :: a, b
    real                             :: ang_a(3), ang_b(3), range_a(3), range_b(3), mat(3,3)
    integer                          :: i

    same_shape = .false.
    if (a%itype /= b%itype) return

    ang_a = [a%ang1, a%ang2, a%ang3]
    ang_b = [b%ang1, b%ang2, b%ang3]
    if (all(abs(modulo(ang_a - ang_b + 180.0, 360.0) - 180.0) <= ANGLE_TOL)) ang_a = ang_b

    range_a = safe_ranges(a)
    range_b = safe_ranges(b)
    mat = matmul(calc_rotmat(ang_a(1), ang_a(2), ang_a(3), 1.0, 1.0), &
                 transpose(calc_rotmat(ang_b(1), ang_b(2), ang_b(3), 1.0, 1.0)))
    do i=1, 3
      mat(i,:) = mat(i,:) / range_a(i) * range_b
    end do
    mat = matmul(transpose(mat), mat)      ! Identity when the ellipsoids are equal
    do i=1, 3
      mat(i,i) = mat(i,i) - 1.0
    end do
    same_shape = maxval(abs(mat)) <= SHAPE_TOL

  end function same_shape

!-------------------------------------------------------------------------------------------------!

  pure logical function exceeds(cross, direct1, direct2)
    implicit none
    real, intent(in)                 :: cross, direct1, direct2

    exceeds = abs(cross) > (1.0 + SILL_TOL) * sqrt(direct1 * direct2)
  end function exceeds

!-------------------------------------------------------------------------------------------------!

  pure logical function is_psd(mat)
    ! True if a symmetric matrix has no negative eigenvalues (within SILL_TOL).
    ! Cholesky of the correlation matrix plus a small diagonal
    implicit none
    real, intent(in)                 :: mat(:,:)
    real                             :: chol(size(mat,1),size(mat,1)), scale(size(mat,1)), pivot
    integer                          :: i, j, n

    n = size(mat, 1)
    scale = 0.0
    do i=1, n
      if (mat(i,i) > 0.0) scale(i) = 1.0 / sqrt(mat(i,i))
    end do

    is_psd = .false.
    chol = 0.0
    do j=1, n
      pivot = mat(j,j)*scale(j)**2 + SILL_TOL - sum(chol(j,1:j-1)**2)
      if (pivot <= 0.0) return
      chol(j,j) = sqrt(pivot)
      do i=j+1, n
        chol(i,j) = (mat(i,j)*scale(i)*scale(j) - sum(chol(i,1:j-1)*chol(j,1:j-1))) / chol(j,j)
      end do
    end do
    is_psd = .true.

  end function is_psd

!-------------------------------------------------------------------------------------------------!

  function describe(vgm) result(text)
    implicit none
    type(t_vgm), intent(in)          :: vgm
    character(:), allocatable        :: text

    text = VGM_NAMES(vgm%itype)//" structure (ranges "//num(vgm%a_hmin)//", "//num(vgm%a_hmax)
    if (vgm%ndim == 3) text = text//", "//num(vgm%a_vert)
    text = text//")"
  end function describe

!-------------------------------------------------------------------------------------------------!

  function num(value) result(text)
    ! Short text for a number
    implicit none
    real, intent(in)                 :: value
    character(:), allocatable        :: text
    character(24)                    :: buffer
    integer                          :: last

    if (value /= 0.0 .and. (abs(value) < 1.0e-3 .or. abs(value) >= 1.0e7)) then
      write(buffer, '(es10.3)') value
      text = trim(adjustl(buffer))
    else
      write(buffer, '(f16.4)') value
      last = len_trim(buffer)
      do while (buffer(last:last) == '0')
        last = last - 1
      end do
      if (buffer(last:last) == '.') last = last - 1
      text = trim(adjustl(buffer(1:last)))
    end if
  end function num

!-------------------------------------------------------------------------------------------------!

  subroutine warn_once(message)
    ! The same variograms can be used by several primaries and HSUs
    use m_error_handler, only: warning_handler, warnings
    use m_vstringlist, only: vstrlist_length, vstrlist_index
    use m_vstring, only: vstring_cast
    implicit none
    character(*), intent(in)         :: message
    character(len(message)+1)        :: existing
    integer                          :: i

    do i=1, vstrlist_length(warnings)
      call vstring_cast(vstrlist_index(warnings, i), existing)
      if (trim(existing) == message) return
    end do
    call warning_handler(message)
  end subroutine warn_once

!-------------------------------------------------------------------------------------------------!

end module m_variogram_checks
