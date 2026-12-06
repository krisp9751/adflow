module turboBCData
    !
    ! Data structures for turbomachinery boundary conditions in ADflow:
    !   1. Radial inlet total-condition + angle + turbulence profile (SI table)
    !   2. Radial equilibrium static-pressure outflow (midspan p_mid anchor)
    !   3. Inter-row constant-area mixed-out mixing planes (axial/general axis)
    !
    use constants, only: intType, realType, maxCGNSNameLen
    implicit none
    save

    integer(kind=intType), parameter :: maxRadialInlets = 8
    integer(kind=intType), parameter :: maxRadEqOutflows = 8
    integer(kind=intType), parameter :: maxMixingPlanes = 16

    type radialInletType
        logical :: active = .false.
        character(len=maxCGNSNameLen) :: famName = ""
        integer(kind=intType) :: famID = 0
        real(kind=realType) :: axis(3) = (/1.0_realType, 0.0_realType, 0.0_realType/)
        real(kind=realType) :: origin(3) = (/0.0_realType, 0.0_realType, 0.0_realType/)
        integer(kind=intType) :: nPts = 0
        real(kind=realType), allocatable :: rTab(:)
        real(kind=realType), allocatable :: ptTab(:)
        real(kind=realType), allocatable :: ttTab(:)
        real(kind=realType), allocatable :: alphaRadTab(:)
        real(kind=realType), allocatable :: phiRadTab(:)
        real(kind=realType), allocatable :: nuTildeTab(:)
    end type radialInletType

    type radEqOutflowType
        logical :: active = .false.
        logical :: initialized = .false.
        character(len=maxCGNSNameLen) :: famName = ""
        integer(kind=intType) :: famID = 0
        real(kind=realType) :: axis(3) = (/1.0_realType, 0.0_realType, 0.0_realType/)
        real(kind=realType) :: origin(3) = (/0.0_realType, 0.0_realType, 0.0_realType/)
        real(kind=realType) :: pMidSI = 101325.0_realType
        real(kind=realType) :: pMidSId = 0.0_realType
        real(kind=realType) :: relax = 0.5_realType
        integer(kind=intType) :: nBands = 40
        integer(kind=intType) :: nValid = 0
        real(kind=realType), allocatable :: rBand(:)
        real(kind=realType), allocatable :: pBandSI(:)
    end type radEqOutflowType

    type mixingPlaneType
        logical :: active = .false.
        logical :: initialized = .false.
        character(len=maxCGNSNameLen) :: upFamName = ""
        character(len=maxCGNSNameLen) :: downFamName = ""
        integer(kind=intType) :: upFamID = 0
        integer(kind=intType) :: downFamID = 0
        real(kind=realType) :: axis(3) = (/1.0_realType, 0.0_realType, 0.0_realType/)
        real(kind=realType) :: origin(3) = (/0.0_realType, 0.0_realType, 0.0_realType/)
        integer(kind=intType) :: nBands = 40
        real(kind=realType) :: relax = 0.3_realType
        real(kind=realType) :: machLimit = 0.03_realType
        logical :: turbTransfer = .true.
        ! Cached SI profiles (upstream mixed-out -> downstream inlet, downstream mixed-out -> upstream outlet)
        integer(kind=intType) :: nUpValid = 0
        real(kind=realType), allocatable :: rUp(:)
        real(kind=realType), allocatable :: ptUp(:)
        real(kind=realType), allocatable :: ttUp(:)
        real(kind=realType), allocatable :: daUp(:)
        real(kind=realType), allocatable :: drUp(:)
        real(kind=realType), allocatable :: dtUp(:)
        real(kind=realType), allocatable :: nuUp(:)
        integer(kind=intType) :: nDownValid = 0
        real(kind=realType), allocatable :: rDown(:)
        real(kind=realType), allocatable :: psDown(:)
        ! Monitoring diagnostics (full-annulus mass flow in kg/s if periodic, else passage)
        real(kind=realType) :: mdotUp = 0.0_realType
        real(kind=realType) :: mdotDown = 0.0_realType
    end type mixingPlaneType

    integer(kind=intType) :: nRadialInlets = 0
    integer(kind=intType) :: nRadEqOutflows = 0
    integer(kind=intType) :: nMixingPlanes = 0

    type(radialInletType) :: radialInlets(maxRadialInlets)
    type(radEqOutflowType) :: radEqOutflows(maxRadEqOutflows)
    type(mixingPlaneType) :: mixingPlanes(maxMixingPlanes)

    logical :: turboBCFreezeUpdates = .false.
    integer(kind=intType) :: turboBCUpdateFreq = 1
    integer(kind=intType) :: turboBCUpdateCounter = 0

contains

    subroutine clearTurboBCs()
        implicit none
        integer(kind=intType) :: i

        do i = 1, maxRadialInlets
            radialInlets(i)%active = .false.
            radialInlets(i)%nPts = 0
            if (allocated(radialInlets(i)%rTab)) deallocate (radialInlets(i)%rTab)
            if (allocated(radialInlets(i)%ptTab)) deallocate (radialInlets(i)%ptTab)
            if (allocated(radialInlets(i)%ttTab)) deallocate (radialInlets(i)%ttTab)
            if (allocated(radialInlets(i)%alphaRadTab)) deallocate (radialInlets(i)%alphaRadTab)
            if (allocated(radialInlets(i)%phiRadTab)) deallocate (radialInlets(i)%phiRadTab)
            if (allocated(radialInlets(i)%nuTildeTab)) deallocate (radialInlets(i)%nuTildeTab)
        end do
        nRadialInlets = 0

        do i = 1, maxRadEqOutflows
            radEqOutflows(i)%active = .false.
            radEqOutflows(i)%initialized = .false.
            radEqOutflows(i)%pMidSId = 0.0_realType
            radEqOutflows(i)%nValid = 0
            if (allocated(radEqOutflows(i)%rBand)) deallocate (radEqOutflows(i)%rBand)
            if (allocated(radEqOutflows(i)%pBandSI)) deallocate (radEqOutflows(i)%pBandSI)
        end do
        nRadEqOutflows = 0

        do i = 1, maxMixingPlanes
            mixingPlanes(i)%active = .false.
            mixingPlanes(i)%initialized = .false.
            mixingPlanes(i)%nUpValid = 0
            mixingPlanes(i)%nDownValid = 0
            if (allocated(mixingPlanes(i)%rUp)) deallocate (mixingPlanes(i)%rUp)
            if (allocated(mixingPlanes(i)%ptUp)) deallocate (mixingPlanes(i)%ptUp)
            if (allocated(mixingPlanes(i)%ttUp)) deallocate (mixingPlanes(i)%ttUp)
            if (allocated(mixingPlanes(i)%daUp)) deallocate (mixingPlanes(i)%daUp)
            if (allocated(mixingPlanes(i)%drUp)) deallocate (mixingPlanes(i)%drUp)
            if (allocated(mixingPlanes(i)%dtUp)) deallocate (mixingPlanes(i)%dtUp)
            if (allocated(mixingPlanes(i)%nuUp)) deallocate (mixingPlanes(i)%nuUp)
            if (allocated(mixingPlanes(i)%rDown)) deallocate (mixingPlanes(i)%rDown)
            if (allocated(mixingPlanes(i)%psDown)) deallocate (mixingPlanes(i)%psDown)
        end do
        nMixingPlanes = 0
        turboBCUpdateCounter = 0
    end subroutine clearTurboBCs

    subroutine zeroTurboBCSeeds()
        implicit none
        integer(kind=intType) :: i
        do i = 1, maxRadEqOutflows
            radEqOutflows(i)%pMidSId = 0.0_realType
        end do
    end subroutine zeroTurboBCSeeds

end module turboBCData
