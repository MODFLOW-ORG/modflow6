!> @brief Stranded mass left behind by a falling water table
!!
!! Transfers are paired, so mass is conserved by construction.
!<
module StrandedMassModule

  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO, DONE, LENMEMPATH
  use MemoryManagerModule, only: mem_allocate, mem_deallocate
  use MemoryHelperModule, only: create_mem_path

  implicit none
  private
  public :: StrandedMassType
  public :: strand_rate_sorbed, exchange_volume
  public :: return_fraction, decay_amount, zero_order_amount, flush_fraction, &
            deposit_fraction

  !> @brief Stranded mass reservoirs for one transport domain
  !!
  !! The reservoir is split so each part decays at the rate of its phase.
  !<
  type :: StrandedMassType
    character(len=LENMEMPATH) :: memoryPath = '' !< memory path of the reservoir
    integer(I4B), pointer :: nodes => null() !< number of cells
    real(DP), dimension(:), pointer, contiguous :: stranded_dissolved => null() !< mass stranded from retained water
    real(DP), dimension(:), pointer, contiguous :: stranded_sorbed => null() !< sorbate stranded in the drained part of the cell
    real(DP), dimension(:), pointer, contiguous :: vol_retained => null() !< volume of water the dissolved reservoir holds
    real(DP), dimension(:), pointer, contiguous :: held_srb => null() !< drained fraction of the cell that the sorbed reservoir represents
    real(DP), dimension(:), pointer, contiguous :: stranded_et => null() !< solute left in the drained part of the cell by evapotranspiration
    real(DP), dimension(:), pointer, contiguous :: held_et => null() !< drained fraction of the cell that the evapotranspiration reservoir represents
    real(DP), dimension(:), pointer, contiguous :: stranded_dissolved0 => null() !< mass stranded from retained water at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: stranded_sorbed0 => null() !< sorbate stranded in the drained part of the cell at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: vol_retained0 => null() !< water volume of the dissolved reservoir at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: held_srb0 => null() !< sorbed drained fraction at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: stranded_et0 => null() !< evapotranspiration reservoir at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: held_et0 => null() !< evapotranspiration drained fraction at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: ratestrand => null() !< mobile-side transfer rate, positive on return
    real(DP), dimension(:), pointer, contiguous :: ratedcystrand => null() !< decay rate of the dissolved reservoir
    real(DP), dimension(:), pointer, contiguous :: ratedcystrands => null() !< decay rate of the sorbed reservoir
  contains
    procedure :: init => strand_init
    procedure :: da => strand_da
    procedure :: total => strand_total
    procedure :: advance => strand_advance
    procedure :: restore => strand_restore
  end type StrandedMassType

contains

  !> @brief Allocate the reservoirs for a domain
  !<
  subroutine strand_init(this, name_model, subcomponent, nodes)
    class(StrandedMassType) :: this
    character(len=*), intent(in) :: name_model !< name of the transport model
    character(len=*), intent(in) :: subcomponent !< owning package, so paths do not collide
    integer(I4B), intent(in) :: nodes !< number of cells
    integer(I4B) :: n

    this%memoryPath = create_mem_path(name_model, subcomponent)

    call mem_allocate(this%nodes, 'NODES', this%memoryPath)
    this%nodes = nodes

    call mem_allocate(this%stranded_dissolved, nodes, 'STRAND_DSLV', &
                      this%memoryPath)
    call mem_allocate(this%stranded_sorbed, nodes, 'STRANDED_SORBED', &
                      this%memoryPath)
    call mem_allocate(this%vol_retained, nodes, 'VOL_RETAINED', this%memoryPath)
    call mem_allocate(this%held_srb, nodes, 'HELD_SRB', this%memoryPath)
    call mem_allocate(this%stranded_dissolved0, nodes, 'STRAND_DSLV0', &
                      this%memoryPath)
    call mem_allocate(this%stranded_sorbed0, nodes, 'STRANDED_SRB0', &
                      this%memoryPath)
    call mem_allocate(this%vol_retained0, nodes, 'VOL_RETAINED0', this%memoryPath)
    call mem_allocate(this%held_srb0, nodes, 'HELD_SRB0', this%memoryPath)
    call mem_allocate(this%stranded_et, nodes, 'STRANDED_ET', this%memoryPath)
    call mem_allocate(this%held_et, nodes, 'HELD_ET', this%memoryPath)
    call mem_allocate(this%stranded_et0, nodes, 'STRANDED_ET0', this%memoryPath)
    call mem_allocate(this%held_et0, nodes, 'HELD_ET0', this%memoryPath)
    call mem_allocate(this%ratestrand, nodes, 'RATESTRAND', this%memoryPath)
    call mem_allocate(this%ratedcystrand, nodes, 'RATEDCYSTRAND', &
                      this%memoryPath)
    call mem_allocate(this%ratedcystrands, nodes, 'RATEDCYSTRANDS', &
                      this%memoryPath)

    do n = 1, nodes
      this%stranded_dissolved(n) = DZERO
      this%stranded_sorbed(n) = DZERO
      this%vol_retained(n) = DZERO
      this%held_srb(n) = DZERO
      this%stranded_dissolved0(n) = DZERO
      this%stranded_sorbed0(n) = DZERO
      this%vol_retained0(n) = DZERO
      this%held_srb0(n) = DZERO
      this%stranded_et(n) = DZERO
      this%held_et(n) = DZERO
      this%stranded_et0(n) = DZERO
      this%held_et0(n) = DZERO
      this%ratestrand(n) = DZERO
      this%ratedcystrand(n) = DZERO
      this%ratedcystrands(n) = DZERO
    end do
  end subroutine strand_init

  !> @brief Deallocate the reservoirs
  !<
  subroutine strand_da(this)
    class(StrandedMassType) :: this

    call mem_deallocate(this%stranded_dissolved)
    call mem_deallocate(this%stranded_sorbed)
    call mem_deallocate(this%vol_retained)
    call mem_deallocate(this%held_srb)
    call mem_deallocate(this%stranded_dissolved0)
    call mem_deallocate(this%stranded_sorbed0)
    call mem_deallocate(this%vol_retained0)
    call mem_deallocate(this%held_srb0)
    call mem_deallocate(this%stranded_et)
    call mem_deallocate(this%held_et)
    call mem_deallocate(this%stranded_et0)
    call mem_deallocate(this%held_et0)
    call mem_deallocate(this%ratestrand)
    call mem_deallocate(this%ratedcystrand)
    call mem_deallocate(this%ratedcystrands)
    call mem_deallocate(this%nodes)
  end subroutine strand_da

  !> @brief Stranded mass held in cell n
  !<
  function strand_total(this, n) result(mass)
    class(StrandedMassType) :: this
    integer(I4B), intent(in) :: n !< cell number
    real(DP) :: mass

    mass = this%stranded_dissolved(n) + this%stranded_sorbed(n) + &
           this%stranded_et(n)
  end function strand_total

  !> @brief Start a new time step from the end of the one just completed
  !<
  subroutine strand_advance(this)
    class(StrandedMassType) :: this
    integer(I4B) :: n

    do n = 1, this%nodes
      this%stranded_dissolved0(n) = this%stranded_dissolved(n)
      this%stranded_sorbed0(n) = this%stranded_sorbed(n)
      this%vol_retained0(n) = this%vol_retained(n)
      this%held_srb0(n) = this%held_srb(n)
      this%stranded_et0(n) = this%stranded_et(n)
      this%held_et0(n) = this%held_et(n)
    end do
  end subroutine strand_advance

  !> @brief Return to the start of a time step that is repeated
  !<
  subroutine strand_restore(this)
    class(StrandedMassType) :: this
    integer(I4B) :: n

    do n = 1, this%nodes
      this%stranded_dissolved(n) = this%stranded_dissolved0(n)
      this%stranded_sorbed(n) = this%stranded_sorbed0(n)
      this%vol_retained(n) = this%vol_retained0(n)
      this%held_srb(n) = this%held_srb0(n)
      this%stranded_et(n) = this%stranded_et0(n)
      this%held_et(n) = this%held_et0(n)
    end do
  end subroutine strand_restore

  !> @brief Rate at which sorbed solute is stranded by drainage
  !<
  pure function strand_rate_sorbed(ds, vcell, volfracm, rhob, sval, delt) &
    result(rate)
    real(DP), intent(in) :: ds !< decrease in saturation over the step
    real(DP), intent(in) :: vcell !< cell volume
    real(DP), intent(in) :: volfracm !< volume fraction of the domain
    real(DP), intent(in) :: rhob !< bulk density
    real(DP), intent(in) :: sval !< sorbed concentration from the isotherm
    real(DP), intent(in) :: delt !< length of the time step
    real(DP) :: rate

    rate = ds * vcell * volfracm * rhob * sval / delt
  end function strand_rate_sorbed

  !> @brief Water exchanged with the drained part of a cell over a step
  !!
  !! The decrease in mobile water volume less the water released to specific
  !! yield storage; positive when water stays behind, negative when it returns.
  !<
  pure function exchange_volume(dsat, vcell, thetam, released) result(vex)
    real(DP), intent(in) :: dsat !< decrease in saturation over the step
    real(DP), intent(in) :: vcell !< cell volume
    real(DP), intent(in) :: thetam !< mobile domain porosity
    real(DP), intent(in) :: released !< water volume released to storage
    real(DP) :: vex

    vex = dsat * vcell * thetam - released
  end function exchange_volume

  !> @brief Share of the reservoirs returned by rewetting
  !!
  !! The share of the drained fraction, or of the water volume, that a
  !! reservoir represents that returns, so that a full cycle returns exactly
  !! what it stranded, however small the drained part.
  !<
  pure function return_fraction(dw, held) result(f)
    real(DP), intent(in) :: dw !< saturation or water volume that returns
    real(DP), intent(in) :: held !< drained fraction or water volume of the reservoir
    real(DP) :: f

    if (dw <= DZERO .or. held <= DZERO) then
      f = DZERO
    else if (dw >= held) then
      f = DONE
    else
      f = dw / held
    end if
  end function return_fraction

  !> @brief Mass lost from a reservoir to first-order decay over a step
  !!
  !! A negative rate is production and returns a negative amount.
  !<
  pure function decay_amount(mass, lambda, delt) result(amount)
    real(DP), intent(in) :: mass !< mass held in the reservoir
    real(DP), intent(in) :: lambda !< first-order decay rate
    real(DP), intent(in) :: delt !< length of the time step
    real(DP) :: amount

    if (lambda == DZERO .or. mass <= DZERO) then
      amount = DZERO
    else
      amount = mass * (DONE - exp(-lambda * delt))
    end if
  end function decay_amount

  !> @brief Mass lost from a reservoir to zero-order decay over a step
  !!
  !! Decay cannot remove more than the reservoir holds; a negative rate is
  !! production and is not limited.
  !<
  pure function zero_order_amount(mass, rate, delt) result(amount)
    real(DP), intent(in) :: mass !< mass held in the reservoir
    real(DP), intent(in) :: rate !< zero-order rate for the whole reservoir
    real(DP), intent(in) :: delt !< length of the time step
    real(DP) :: amount

    amount = rate * delt
    if (amount > mass) amount = max(mass, DZERO)
  end function zero_order_amount

  !> @brief Fraction of a reservoir that recharge flushes over a time step
  !!
  !! Recharge passing through the drained part of the cell flushes it as a
  !! well-mixed volume, so the fraction does not depend on the time step.
  !<
  pure function flush_fraction(qrch, delt, vdrained) result(f)
    real(DP), intent(in) :: qrch !< recharge entering the cell
    real(DP), intent(in) :: delt !< length of the time step
    real(DP), intent(in) :: vdrained !< drained pore volume of the cell
    real(DP) :: f

    if (qrch <= DZERO) then
      f = DZERO
    else if (vdrained <= DZERO) then
      f = DONE
    else
      f = DONE - exp(-qrch * delt / vdrained)
    end if
  end function flush_fraction

  !> @brief Fraction of the solute deposited over a time step that stays
  !!
  !! Recharge flushes part of what is deposited during the time step itself,
  !! which keeps the balance between deposition and flushing independent of
  !! the length of the time step.
  !<
  pure function deposit_fraction(qrch, delt, vdrained) result(g)
    real(DP), intent(in) :: qrch !< recharge entering the cell
    real(DP), intent(in) :: delt !< length of the time step
    real(DP), intent(in) :: vdrained !< drained pore volume of the cell
    real(DP) :: g
    real(DP) :: x

    if (qrch <= DZERO) then
      g = DONE
    else if (vdrained <= DZERO) then
      g = DZERO
    else
      x = qrch * delt / vdrained
      if (x < 1.0e-8_DP) then
        g = DONE - 0.5_DP * x
      else
        g = (DONE - exp(-x)) / x
      end if
    end if
  end function deposit_fraction

end module StrandedMassModule
