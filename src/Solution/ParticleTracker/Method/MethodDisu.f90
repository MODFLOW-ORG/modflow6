module MethodDisuModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DHALF, DONE, DEM5, LENBIGLINE
  use SimModule, only: store_error, store_error_filename, count_errors
  use MethodModule, only: MethodType, LEVEL_FEATURE, LEVEL_SUBFEATURE
  use MethodModelModule, only: MethodModelType
  use MethodCellPollockModule, only: create_method_cell_pollock
  use MethodCellPollockQuadModule, only: create_method_cell_quad
  use MethodCellTernaryModule, only: create_method_cell_ternary
  use MethodCellPassToBotModule, only: create_method_cell_ptb
  use CellDefnModule, only: CellDefnType, SATURATION_DRY, &
                            SATURATION_WATERTABLE, SATURATION_SATURATED
  use CellPolyModule, only: CellPolyType, create_cell_poly
  use ParticleModule, only: ParticleType, TERM_BOUNDARY
  use ArrayHandlersModule, only: ExpandArray
  use GeomUtilModule, only: point_in_polygon, polygon_overlap, &
                            segment_overlap, nearest_on_segment
  implicit none

  private
  public :: MethodDisuType
  public :: create_method_disu

  !> @brief Geometric tolerance, relative to cell size
  real(DP), parameter :: GEOTOL = DEM5

  !> @brief Tracking method for unstructured (DISU) grids.
  !!
  !! The polygon used for tracking has the vertices listed in the input,
  !! plus one wherever two neighbors meet partway along an edge, so each
  !! neighbor along a side has a face of its own.
  !!
  !! A link joins a cell face to a connection. A face has several links
  !! if several neighbors share it. A connection has several links if the
  !! cells share more than one edge.
  !<
  type, extends(MethodModelType) :: MethodDisuType
    private
    integer(I4B), allocatable :: iavert(:) !< cell pointer into polygon arrays
    real(DP), allocatable :: xvert(:) !< tracking polygon vertices
    real(DP), allocatable :: yvert(:) !< tracking polygon vertices
    integer(I4B), allocatable :: iedge(:) !< input edge containing each tracking edge
    real(DP), allocatable :: fedge(:) !< fraction of the input edge's length
    integer(I4B), allocatable :: ialink(:) !< cell pointer into link arrays
    integer(I4B), allocatable :: iface(:) !< cell face of each link
    integer(I4B), allocatable :: inbr(:) !< connection of each link, as an offset from the cell's diagonal
    real(DP), allocatable :: fflow(:) !< fraction of the connection's flow
    logical(LGP), allocatable :: keepz(:) !< whether particles keep their elevation (size njas)
    logical(LGP) :: sumfaces = .false. !< whether faces may have several neighbors
  contains
    procedure, public :: apply => apply_disu !< apply the DISU tracking method
    procedure, public :: deallocate !< deallocate arrays and scalars
    procedure, public :: load => load_disu !< load the cell method
    procedure, public :: load_grid !< match connections to cell faces
    procedure, public :: load_cell_defn !< load cell definition from the grid
    procedure, public :: pass => pass_disu !< pass the particle to the next cell
    procedure :: load_cell_saturation_status
    procedure :: load_cell_boundary_flows
    procedure :: load_cell_face_flows
    procedure :: cap_cell_wt_flow
    procedure, private :: add_cell_polygon
    procedure, private :: add_cell_links
    procedure, private :: check_cell_faces
    procedure, private :: load_cell_properties
    procedure, private :: load_cell_polygon
    procedure, private :: load_cell_neighbors
    procedure, private :: get_link_flow
    procedure, private :: get_link_distance
    procedure, private :: find_exit_link
    procedure, private :: load_particle
    procedure, private :: update_flowja
  end type MethodDisuType

contains

  !> @brief Create a new unstructured grid (DISU) tracking method
  subroutine create_method_disu(method)
    ! dummy
    type(MethodDisuType), pointer :: method
    ! local
    type(CellPolyType), pointer :: cell

    allocate (method)
    allocate (method%name)
    call create_cell_poly(cell)
    method%cell => cell
    method%name = "disu"
    method%delegates = .true.

    ! Create cell methods this method can delegate to
    call create_method_cell_pollock(method%method_cell_plck)
    call create_method_cell_quad(method%method_cell_quad)
    call create_method_cell_ternary(method%method_cell_tern)
    call create_method_cell_ptb(method%method_cell_ptb)
  end subroutine create_method_disu

  !> @brief Destroy the tracking method
  subroutine deallocate (this)
    class(MethodDisuType), intent(inout) :: this
    deallocate (this%name)

    if (allocated(this%iavert)) then
      deallocate (this%iavert, this%xvert, this%yvert, this%iedge, &
                  this%fedge, this%ialink, this%iface, this%inbr, &
                  this%fflow, this%keepz)
    end if

    ! Deallocate owned cell methods
    call this%method_cell_plck%deallocate()
    deallocate (this%method_cell_plck)
    call this%method_cell_quad%deallocate()
    deallocate (this%method_cell_quad)
    call this%method_cell_tern%deallocate()
    deallocate (this%method_cell_tern)
    call this%method_cell_ptb%deallocate()
    deallocate (this%method_cell_ptb)
  end subroutine deallocate

  !> @brief Build tracking polygons and match connections to cell faces.
  !!
  !! It is an error if a connection matches no face. Unless sumfaces is
  !! true, it is also an error if a face is shared by several neighbors or
  !! partly covered by its neighbor.
  !<
  subroutine load_grid(this, sumfaces, filename)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    logical(LGP), intent(in) :: sumfaces !< whether faces may have several neighbors
    character(len=*), intent(in) :: filename !< input file name for errors
    ! local
    integer(I4B) :: ic, nvert, nlink
    integer(I4B) :: nunmatched, nshared
    integer(I4B) :: iunmatched(2), ishared
    logical(LGP) :: shared
    character(len=LENBIGLINE) :: errmsg

    this%sumfaces = sumfaces
    associate (dis => this%fmi%dis)
      allocate (this%iavert(dis%nodes + 1))
      allocate (this%xvert(8 * dis%nodes))
      allocate (this%yvert(8 * dis%nodes))
      allocate (this%iedge(8 * dis%nodes))
      allocate (this%fedge(8 * dis%nodes))
      allocate (this%ialink(dis%nodes + 1))
      allocate (this%iface(dis%nja))
      allocate (this%inbr(dis%nja))
      allocate (this%fflow(dis%nja))
      allocate (this%keepz(dis%njas))
      this%keepz = .false.

      nvert = 0
      nlink = 0
      nunmatched = 0
      nshared = 0
      this%iavert(1) = 1
      this%ialink(1) = 1
      do ic = 1, dis%nodes
        call this%add_cell_polygon(ic, nvert)
        this%iavert(ic + 1) = nvert + 1
        call this%add_cell_links(ic, nlink, nunmatched, iunmatched)
        this%ialink(ic + 1) = nlink + 1
        call this%check_cell_faces(ic, shared)
        if (shared) then
          nshared = nshared + 1
          if (nshared == 1) ishared = dis%get_nodeuser(ic)
        end if
      end do
    end associate

    if (nunmatched > 0) then
      write (errmsg, '(a,i0,a,i0,a,i0,a)') &
        'PRT requires each connection in a DISU grid to match a cell face. &
        &A horizontal connection must join cells that share part of an edge, &
        &and whose elevations overlap if IHC is 2. A vertical connection must &
        &join cells that overlap in plan view. Connections that match no face: ', &
        nunmatched, '. The first is between cells ', iunmatched(1), ' and ', &
        iunmatched(2), '.'
      call store_error(errmsg)
    end if
    if (nshared > 0 .and. .not. sumfaces) then
      write (errmsg, '(a,i0,a,i0,a)') &
        'PRT does not support DISU grids in which a cell face is shared by &
        &several neighbors, one above another on a side face or side by side &
        &on a top or bottom face, or is only partly covered by its neighbor. &
        &Cells with such faces: ', nshared, '. The first is cell ', &
        ishared, '.'
      call store_error(errmsg)
    end if
    if (count_errors() > 0) call store_error_filename(filename)
  end subroutine load_grid

  !> @brief Add a cell's tracking polygon.
  subroutine add_cell_polygon(this, ic, nvert)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    integer(I4B), intent(in) :: ic !< cell number (reduced)
    integer(I4B), intent(inout) :: nvert !< number of vertices so far
    ! local
    real(DP), allocatable :: poly(:, :), polyn(:, :)
    real(DP), allocatable :: cuts(:, :)
    integer(I4B), allocatable :: ncuts(:)
    integer(I4B) :: m, mn, n, nv, nvn, ipos, i, need
    real(DP) :: t(2), tol, elen

    associate (dis => this%fmi%dis)
      call dis%get_polyverts(ic, poly, closed=.true.)
      nv = size(poly, 2) - 1

      ! find where neighbors' faces end, as fractions of each edge's length
      need = 2 * (dis%con%ia(ic + 1) - dis%con%ia(ic))
      allocate (cuts(need, nv))
      allocate (ncuts(nv))
      ncuts = 0
      do ipos = dis%con%ia(ic) + 1, dis%con%ia(ic + 1) - 1
        if (dis%con%mask(ipos) == 0) cycle
        if (dis%con%ihc(dis%con%jas(ipos)) == 0) cycle
        call dis%get_polyverts(dis%con%ja(ipos), polyn, closed=.true.)
        nvn = size(polyn, 2) - 1
        tol = GEOTOL * max(polygon_size(poly), polygon_size(polyn))
        do m = 1, nv
          elen = norm2(poly(:, m + 1) - poly(:, m))
          do mn = 1, nvn
            call segment_overlap(poly(:, m), poly(:, m + 1), &
                                 polyn(:, mn), polyn(:, mn + 1), tol, &
                                 t(1), t(2))
            if (t(2) <= t(1)) cycle
            do i = 1, 2
              call add_cut(cuts(:, m), ncuts(m), t(i), tol / elen)
            end do
          end do
        end do
      end do
    end associate

    ! add the edges, divided at the cuts
    need = nvert + nv + sum(ncuts)
    if (need > size(this%xvert)) then
      n = max(need - size(this%xvert), size(this%xvert))
      call ExpandArray(this%xvert, n)
      call ExpandArray(this%yvert, n)
      call ExpandArray(this%iedge, n)
      call ExpandArray(this%fedge, n)
    end if
    do m = 1, nv
      t(1) = DZERO
      do i = 1, ncuts(m) + 1
        t(2) = DONE
        if (i <= ncuts(m)) t(2) = cuts(i, m)
        nvert = nvert + 1
        this%xvert(nvert) = poly(1, m) + t(1) * (poly(1, m + 1) - poly(1, m))
        this%yvert(nvert) = poly(2, m) + t(1) * (poly(2, m + 1) - poly(2, m))
        this%iedge(nvert) = m
        this%fedge(nvert) = t(2) - t(1)
        t(1) = t(2)
      end do
    end do
  end subroutine add_cell_polygon

  !> @brief Insert a value into a sorted list, unless it's within a
  !! tolerance of a value in the list or of either end of [0, 1].
  subroutine add_cut(cuts, ncuts, t, tol)
    real(DP), intent(inout) :: cuts(:)
    integer(I4B), intent(inout) :: ncuts
    real(DP), intent(in) :: t
    real(DP), intent(in) :: tol
    ! local
    integer(I4B) :: i

    if (t <= tol .or. t >= DONE - tol) return
    if (any(abs(cuts(1:ncuts) - t) <= tol)) return
    i = count(cuts(1:ncuts) < t)
    cuts(i + 2:ncuts + 1) = cuts(i + 1:ncuts)
    cuts(i + 1) = t
    ncuts = ncuts + 1
  end subroutine add_cut

  !> @brief Match a cell's connections to its faces.
  !! Assumes the cell's tracking polygon is already loaded.
  subroutine add_cell_links(this, ic, nlink, nunmatched, iunmatched)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    integer(I4B), intent(in) :: ic !< cell number (reduced)
    integer(I4B), intent(inout) :: nlink !< number of links so far
    integer(I4B), intent(inout) :: nunmatched !< number of connections matching no face so far
    integer(I4B), intent(inout) :: iunmatched(2) !< first cells joined by such a connection
    ! local
    real(DP), allocatable :: poly(:, :), polyn(:, :)
    integer(I4B) :: ipos, icn, ihc, iv0, nv, nvn, m, mn, nlink0, n
    real(DP) :: t0, t1, tol, size1, size2, thk, elen
    logical(LGP) :: overlaps

    iv0 = this%iavert(ic) - 1
    nv = this%iavert(ic + 1) - this%iavert(ic)
    call this%load_cell_polygon(ic, poly)
    associate (dis => this%fmi%dis)
      do ipos = dis%con%ia(ic) + 1, dis%con%ia(ic + 1) - 1
        if (dis%con%mask(ipos) == 0) cycle
        icn = dis%con%ja(ipos)
        ihc = dis%con%ihc(dis%con%jas(ipos))
        call dis%get_polyverts(icn, polyn, closed=.true.)
        nvn = size(polyn, 2) - 1
        size1 = polygon_size(poly)
        size2 = polygon_size(polyn)

        ! a connection has at most one link per face
        n = nlink + nv
        if (n > size(this%iface)) then
          n = max(n - size(this%iface), size(this%iface))
          call ExpandArray(this%iface, n)
          call ExpandArray(this%inbr, n)
          call ExpandArray(this%fflow, n)
        end if

        nlink0 = nlink
        if (ihc == 0) then
          tol = GEOTOL * min(size1, size2)**2
          if (polygon_overlap(poly(:, 1:nv), polyn(:, 1:nvn)) > tol) then
            nlink = nlink + 1
            this%iface(nlink) = nv + 3
            if (icn > ic) this%iface(nlink) = nv + 2
            this%fflow(nlink) = DONE
          end if
        else
          overlaps = .true.
          if (ihc == 2) then
            this%keepz(dis%con%jas(ipos)) = .true.
            thk = min(dis%top(ic) - dis%bot(ic), dis%top(icn) - dis%bot(icn))
            overlaps = min(dis%top(ic), dis%top(icn)) - &
                       max(dis%bot(ic), dis%bot(icn)) > GEOTOL * thk
          end if
          tol = GEOTOL * max(size1, size2)
          if (overlaps) then
            do m = 1, nv
              do mn = 1, nvn
                call segment_overlap(poly(:, m), poly(:, m + 1), &
                                     polyn(:, mn), polyn(:, mn + 1), tol, &
                                     t0, t1)
                ! edges are already divided where neighbors meet, so the
                ! neighbor spans the edge if it contains the midpoint
                if (t0 < DHALF .and. t1 > DHALF) then
                  nlink = nlink + 1
                  elen = norm2(poly(:, m + 1) - poly(:, m))
                  this%iface(nlink) = m
                  this%fflow(nlink) = elen
                  exit
                end if
              end do
            end do
            ! divide flow between edges by length
            if (nlink > nlink0) &
              this%fflow(nlink0 + 1:nlink) = this%fflow(nlink0 + 1:nlink) / &
                                             sum(this%fflow(nlink0 + 1:nlink))
          end if
        end if
        this%inbr(nlink0 + 1:nlink) = ipos - dis%con%ia(ic)

        if (nlink == nlink0) then
          nunmatched = nunmatched + 1
          if (nunmatched == 1) &
            iunmatched = (/dis%get_nodeuser(ic), dis%get_nodeuser(icn)/)
        end if
      end do
    end associate
  end subroutine add_cell_links

  !> @brief Check whether any of a cell's faces is shared by several
  !! neighbors or partly covered by its neighbor. Particles crossing
  !! a side face with several neighbors keep their elevation.
  subroutine check_cell_faces(this, ic, shared)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    integer(I4B), intent(in) :: ic !< cell number (reduced)
    logical(LGP), intent(out) :: shared !< whether there is such a face
    ! local
    real(DP), allocatable :: poly(:, :), polyn(:, :)
    integer(I4B) :: k, k0, k1, nv, nvn, icn, isym
    real(DP) :: tol, cellarea

    shared = .false.
    k0 = this%ialink(ic)
    k1 = this%ialink(ic + 1) - 1
    nv = this%iavert(ic + 1) - this%iavert(ic)
    call this%load_cell_polygon(ic, poly)
    cellarea = polygon_overlap(poly(:, 1:nv), poly(:, 1:nv))
    associate (dis => this%fmi%dis)
      do k = k0, k1
        isym = dis%con%jas(dis%con%ia(ic) + this%inbr(k))
        icn = dis%con%ja(dis%con%ia(ic) + this%inbr(k))
        if (count(this%iface(k0:k1) == this%iface(k)) > 1) then
          shared = .true.
          if (this%iface(k) <= nv) this%keepz(isym) = .true.
        else if (this%iface(k) > nv) then
          call dis%get_polyverts(icn, polyn)
          nvn = size(polyn, 2)
          tol = GEOTOL * polygon_size(poly)**2
          if (polygon_overlap(poly(:, 1:nv), polyn(:, 1:nvn)) < &
              cellarea - tol) shared = .true.
        else if (dis%con%ihc(isym) == 2) then
          tol = GEOTOL * (dis%top(ic) - dis%bot(ic))
          if (dis%top(icn) < dis%top(ic) - tol .or. &
              dis%bot(icn) > dis%bot(ic) + tol) shared = .true.
        end if
      end do
    end associate
  end subroutine check_cell_faces

  !> @brief Load the cell and the tracking method
  subroutine load_disu(this, particle, next_level, submethod)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    integer(I4B), intent(in) :: next_level
    class(MethodType), pointer, intent(inout) :: submethod
    ! local
    integer(I4B) :: ic

    select type (cell => this%cell)
    type is (CellPolyType)
      ic = particle%itrdomain(next_level)
      call this%load_cell_defn(ic, cell%defn)
      call this%load_cell_method(cell, particle, submethod)
    end select
  end subroutine load_disu

  !> @brief Apply the DISU tracking method to a particle.
  subroutine apply_disu(this, particle, tmax)
    class(MethodDisuType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax

    call this%track(particle, 1, tmax)
  end subroutine apply_disu

  !> @brief Pass a particle to the next cell, if there is one
  subroutine pass_disu(this, particle)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    ! local
    integer(I4B) :: k

    associate (defn => this%cell%defn)
      if (defn%facenbr(particle%iboundary(LEVEL_FEATURE)) == 0) then
        call this%terminate(particle, status=TERM_BOUNDARY)
        return
      end if

      k = this%find_exit_link(defn, particle)
      call this%update_flowja(defn, k)
      call this%load_particle(defn, k, particle)
    end associate
  end subroutine pass_disu

  !> @brief Find the link through which the particle leaves the cell.
  !!
  !! If several neighbors share the exit face, this is the one nearest the
  !! particle among those receiving flow from the cell. A particle dropping
  !! through a dry cell goes to the nearest neighbor regardless of flow. In
  !! case of a tie the lowest cell number is chosen.
  !<
  function find_exit_link(this, defn, particle) result(kexit)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), intent(in) :: defn
    type(ParticleType), intent(in) :: particle
    integer(I4B) :: kexit
    ! local
    integer(I4B) :: k
    real(DP) :: dist, distmin
    logical(LGP) :: outflow, outflowexit

    kexit = 0
    distmin = huge(DONE)
    outflowexit = .false.
    do k = this%ialink(defn%icell), this%ialink(defn%icell + 1) - 1
      if (this%iface(k) /= particle%iboundary(LEVEL_FEATURE)) cycle
      outflow = defn%isatstat /= SATURATION_DRY .and. &
                this%get_link_flow(defn, k) < DZERO
      if (outflowexit .and. .not. outflow) cycle
      dist = this%get_link_distance(defn, k, particle)
      if (kexit == 0 .or. (outflow .and. .not. outflowexit) .or. &
          dist < distmin) then
        kexit = k
        distmin = dist
        outflowexit = outflow
      end if
    end do
  end function find_exit_link

  !> @brief Get the distance from a particle on a face to the part of the
  !! face shared with a neighbor. This is a difference in elevation on a
  !! side face and a horizontal distance on a top or bottom face.
  function get_link_distance(this, defn, k, particle) result(dist)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), intent(in) :: defn
    integer(I4B), intent(in) :: k !< link
    type(ParticleType), intent(in) :: particle
    real(DP) :: dist
    ! local
    integer(I4B) :: ic
    real(DP) :: x, y

    associate (dis => this%fmi%dis)
      ic = dis%con%ja(dis%con%ia(defn%icell) + this%inbr(k))
      if (this%iface(k) <= defn%npolyverts) then
        dist = max(DZERO, dis%bot(ic) - particle%z, particle%z - dis%top(ic))
      else
        x = particle%x
        y = particle%y
        call move_into_cell(this, ic, x, y)
        dist = hypot(x - particle%x, y - particle%y)
      end if
    end associate
  end function get_link_distance

  !> @brief Move a point outside a cell's polygon to the nearest edge.
  subroutine move_into_cell(this, ic, x, y)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    integer(I4B), intent(in) :: ic !< cell number (reduced)
    real(DP), intent(inout) :: x
    real(DP), intent(inout) :: y
    ! local
    real(DP), allocatable :: poly(:, :)
    integer(I4B) :: m
    real(DP) :: p(2), pm(2), dist, distmin

    call this%load_cell_polygon(ic, poly)
    if (point_in_polygon(x, y, poly)) return
    distmin = huge(DONE)
    p = (/x, y/)
    do m = 1, size(poly, 2) - 1
      pm = nearest_on_segment(p, poly(:, m), poly(:, m + 1))
      dist = norm2(p - pm)
      if (dist < distmin) then
        distmin = dist
        x = pm(1)
        y = pm(2)
      end if
    end do
  end subroutine move_into_cell

  !> @brief Move the particle through a link into the next cell.
  !!
  !! A particle leaving through the top or bottom enters at the next cell's
  !! bottom or top, which closes any gap between the cells. A particle
  !! leaving through a side keeps its elevation if the connection covers
  !! only part of either cell's height, otherwise its relative height in
  !! the saturated part of the cell.
  !<
  subroutine load_particle(this, defn, k, particle)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), intent(in) :: defn
    integer(I4B), intent(in) :: k !< link
    type(ParticleType), pointer, intent(inout) :: particle
    ! local
    integer(I4B) :: ic, kn, m, ipos, inface
    real(DP) :: zrel, bot, satthk, dist, distmin
    real(DP) :: p(2), v0(2), v1(2)
    real(DP), allocatable :: poly(:, :)

    associate (dis => this%fmi%dis)
      ipos = dis%con%ia(defn%icell) + this%inbr(k)
      ic = dis%con%ja(ipos)
      bot = dis%bot(ic)
      satthk = this%fmi%gwfsat(ic) * (dis%top(ic) - bot)

      if (this%iface(k) == defn%npolyverts + 2) then
        particle%z = dis%top(ic)
      else if (this%iface(k) == defn%npolyverts + 3) then
        particle%z = bot
      else if (this%keepz(dis%con%jas(ipos))) then
        particle%z = min(max(particle%z, bot), bot + satthk)
      else
        zrel = (particle%z - defn%bot) / (defn%top - defn%bot)
        particle%z = bot + zrel * satthk
      end if
      if (this%sumfaces .and. this%iface(k) > defn%npolyverts) &
        call move_into_cell(this, ic, particle%x, particle%y)

      ! entry face, the nearest if the cells share several edges
      inface = 0
      distmin = huge(DONE)
      p = (/particle%x, particle%y/)
      call this%load_cell_polygon(ic, poly)
      do kn = this%ialink(ic), this%ialink(ic + 1) - 1
        if (dis%con%ia(ic) + this%inbr(kn) /= dis%con%isym(ipos)) cycle
        m = this%iface(kn)
        dist = DZERO
        if (m < size(poly, 2)) then
          v0 = poly(:, m)
          v1 = poly(:, m + 1)
          dist = norm2(p - nearest_on_segment(p, v0, v1))
        end if
        if (dist < distmin) then
          distmin = dist
          inface = m
        end if
      end do

      particle%itrdomain(LEVEL_FEATURE) = ic
      particle%icu = dis%get_nodeuser(ic)
      particle%iboundary(LEVEL_FEATURE) = inface
      particle%itrdomain(LEVEL_SUBFEATURE:) = 0
      particle%iboundary(LEVEL_SUBFEATURE:) = 0
    end associate
  end subroutine load_particle

  !> @brief Count a crossing through a link in the intercell mass flows.
  subroutine update_flowja(this, defn, k)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), intent(in) :: defn
    integer(I4B), intent(in) :: k !< link
    ! local
    integer(I4B) :: ipos, isym

    ipos = this%fmi%dis%con%ia(defn%icell) + this%inbr(k)
    isym = this%fmi%dis%con%isym(ipos)
    this%flowja(ipos) = this%flowja(ipos) - DONE
    this%flowja(isym) = this%flowja(isym) + DONE
  end subroutine update_flowja

  !> @brief Load cell definition from the grid
  subroutine load_cell_defn(this, ic, defn)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    integer(I4B), intent(in) :: ic
    type(CellDefnType), pointer, intent(inout) :: defn

    call this%load_cell_properties(ic, defn)
    call this%load_cell_polygon(ic, defn%polyvert)
    defn%npolyverts = size(defn%polyvert, 2) - 1
    defn%inputface = this%iedge(this%iavert(ic):this%iavert(ic + 1) - 1)
    call this%load_cell_neighbors(defn)
    call this%load_cell_saturation_status(defn)
    call this%load_cell_flags(defn)
    call this%load_cell_flows(defn)
  end subroutine load_cell_defn

  !> @brief Load cell properties to cell definition from the grid.
  subroutine load_cell_properties(this, ic, defn)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    integer(I4B), intent(in) :: ic
    type(CellDefnType), pointer, intent(inout) :: defn

    defn%icell = ic
    defn%sat = this%fmi%gwfsat(ic)
    defn%bot = this%fmi%dis%bot(ic)
    defn%top = defn%bot + defn%sat * (this%fmi%dis%top(ic) - defn%bot)
    defn%porosity = this%porosity(ic)
    defn%retfactor = this%retfactor(ic)
    defn%izone = this%izone(ic)
    defn%ilay = 1
  end subroutine load_cell_properties

  !> @brief Load a cell's closed tracking polygon.
  subroutine load_cell_polygon(this, ic, poly)
    ! dummy
    class(MethodDisuType), intent(in) :: this
    integer(I4B), intent(in) :: ic !< cell number (reduced)
    real(DP), allocatable, intent(inout) :: poly(:, :)
    ! local
    integer(I4B) :: iv0, nv

    iv0 = this%iavert(ic) - 1
    nv = this%iavert(ic + 1) - this%iavert(ic)
    if (allocated(poly)) deallocate (poly)
    allocate (poly(2, nv + 1))
    poly(1, 1:nv) = this%xvert(iv0 + 1:iv0 + nv)
    poly(2, 1:nv) = this%yvert(iv0 + 1:iv0 + nv)
    poly(:, nv + 1) = poly(:, 1)
  end subroutine load_cell_polygon

  !> @brief Load face neighbors to cell definition. If several neighbors
  !! share a face, the first is loaded.
  subroutine load_cell_neighbors(this, defn)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: k, nfaces, nslots

    ! expand facenbr array if needed
    nfaces = defn%npolyverts + 3
    nslots = size(defn%facenbr)
    if (nslots < nfaces) call ExpandArray(defn%facenbr, nfaces - nslots)

    defn%facenbr = 0
    do k = this%ialink(defn%icell), this%ialink(defn%icell + 1) - 1
      if (defn%facenbr(this%iface(k)) == 0) &
        defn%facenbr(this%iface(k)) = this%inbr(k)
    end do
    ! List of edge (polygon) faces wraps around
    defn%facenbr(defn%npolyverts + 1) = defn%facenbr(1)
  end subroutine load_cell_neighbors

  !> @brief Set the saturation status of a cell. A full cell has
  !! a water table if any cell above it is dry.
  subroutine load_cell_saturation_status(this, defn)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: k, ic

    if (this%fmi%ibdgwfsat0(defn%icell) == 0) then
      defn%isatstat = SATURATION_DRY
      return
    end if

    if (defn%sat < DONE) then
      defn%isatstat = SATURATION_WATERTABLE
      return
    end if

    defn%isatstat = SATURATION_SATURATED
    do k = this%ialink(defn%icell), this%ialink(defn%icell + 1) - 1
      if (this%iface(k) /= defn%npolyverts + 3) cycle
      ic = this%fmi%dis%con%ja(this%fmi%dis%con%ia(defn%icell) + this%inbr(k))
      if (this%fmi%ibdgwfsat0(ic) == 0) defn%isatstat = SATURATION_WATERTABLE
    end do
  end subroutine load_cell_saturation_status

  !> @brief Load boundary flows. Flow assigned to an input edge is
  !! divided by length among the tracking edges that make it up.
  subroutine load_cell_boundary_flows(this, defn)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: m, iv, nv

    nv = defn%npolyverts
    do m = 1, nv
      iv = this%iavert(defn%icell) + m - 1
      defn%faceflow(m) = defn%faceflow(m) + this%fedge(iv) * &
                         this%fmi%BoundaryFlows(defn%icell, this%iedge(iv))
    end do
    defn%faceflow(nv + 1) = defn%faceflow(1)
    defn%faceflow(nv + 2) = &
      defn%faceflow(nv + 2) + &
      this%fmi%BoundaryFlows(defn%icell, this%fmi%max_faces - 1)
    defn%faceflow(nv + 3) = &
      defn%faceflow(nv + 3) + &
      this%fmi%BoundaryFlows(defn%icell, this%fmi%max_faces)
  end subroutine load_cell_boundary_flows

  !> @brief Add intercell flows to the cell definition's face flows,
  !! summed over the neighbors that share each face.
  subroutine load_cell_face_flows(this, defn)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: k, m

    do k = this%ialink(defn%icell), this%ialink(defn%icell + 1) - 1
      m = this%iface(k)
      defn%faceflow(m) = defn%faceflow(m) + this%get_link_flow(defn, k)
    end do
    defn%faceflow(defn%npolyverts + 1) = defn%faceflow(1)
  end subroutine load_cell_face_flows

  !> @brief Get the flow into the cell through a link.
  !!
  !! There is no upward flow through a water table, unless the cell's top
  !! face is an assigned boundary. This applies to all of the top if the
  !! cell is partially saturated, otherwise to parts under dry cells.
  !<
  function get_link_flow(this, defn, k) result(q)
    ! dummy
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), intent(in) :: defn
    integer(I4B), intent(in) :: k !< link
    real(DP) :: q
    ! local
    integer(I4B) :: ipos

    ipos = this%fmi%dis%con%ia(defn%icell) + this%inbr(k)
    q = this%fflow(k) * this%fmi%gwfflowja(ipos)
    if (this%iface(k) == defn%npolyverts + 3) then
      if (this%fmi%is_boundary_face(defn%icell, this%fmi%max_faces)) return
      if (defn%sat < DONE .or. &
          this%fmi%ibdgwfsat0(this%fmi%dis%con%ja(ipos)) == 0) &
        q = max(DZERO, q)
    end if
  end function get_link_flow

  !> @brief Flow through the water table is capped for each link, before
  !! flows are summed, so there is nothing to do for the face as a whole.
  subroutine cap_cell_wt_flow(this, defn)
    class(MethodDisuType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
  end subroutine cap_cell_wt_flow

  !> @brief Get the larger dimension of a polygon's bounding box.
  pure function polygon_size(poly) result(s)
    real(DP), intent(in) :: poly(:, :)
    real(DP) :: s
    s = max(maxval(poly(1, :)) - minval(poly(1, :)), &
            maxval(poly(2, :)) - minval(poly(2, :)))
  end function polygon_size

end module MethodDisuModule
