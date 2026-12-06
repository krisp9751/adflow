module ggiCommData
    !
    ! Data structures for Non-Matching Abutting (GGI) periodic and non-periodic
    ! (e.g. rotor tip-gap collar) 2-layer halo interpolation, strictly conservative
    ! reciprocal supermesh-facet flux integration, and MPI communication.
    !
    use constants, only: intType, realType
    implicit none
    save

    type ggiLevelType
        logical :: active = .false.
        logical :: conservativeFlux = .true.
        integer(kind=intType) :: nRecvFaces = 0
        integer(kind=intType) :: nStencilTotal = 0
        integer(kind=intType) :: nFacetsTotal = 0

        ! Local receiver face metadata (1..nRecvFaces)
        ! recvBlock(r): local block index (1..nDom)
        ! recvFaceID(r): iMin/iMax/jMin/jMax/kMin/kMax
        ! recvFaceIdx(3, r): (i,j,k) index in porI/porJ/porK
        ! recvInt1(3, r): (i,j,k) of 1st owned interior cell
        ! recvInt2(3, r): (i,j,k) of 2nd owned interior cell
        ! recvHalo1(3, r): (i,j,k) of 1st halo cell
        ! recvHalo2(3, r): (i,j,k) of 2nd halo cell
        ! recvRot(3, 3, r): donor->receiver rotation matrix for velocities
        ! recvPeriodic(r): whether velocity rotation is needed
        ! recvFaceCenter(3, r): centroid of local face
        ! recvResidualS(3, r): geometric area closure dS = S_out - sum(facetS)
        ! stencilStart(r), stencilEnd(r): range in halo stencil arrays
        ! facetStart(r), facetEnd(r): range in reciprocal supermesh facet arrays
        integer(kind=intType), allocatable :: recvBlock(:)
        integer(kind=intType), allocatable :: recvFaceID(:)
        integer(kind=intType), allocatable :: recvFaceIdx(:, :)
        integer(kind=intType), allocatable :: recvInt1(:, :)
        integer(kind=intType), allocatable :: recvInt2(:, :)
        integer(kind=intType), allocatable :: recvHalo1(:, :)
        integer(kind=intType), allocatable :: recvHalo2(:, :)
        real(kind=realType), allocatable :: recvRot(:, :, :)
        logical, allocatable :: recvPeriodic(:)
        logical, allocatable :: recvHasFacets(:)
        real(kind=realType), allocatable :: recvFaceCenter(:, :)
        real(kind=realType), allocatable :: recvResidualS(:, :)
        integer(kind=intType), allocatable :: stencilStart(:)
        integer(kind=intType), allocatable :: stencilEnd(:)
        integer(kind=intType), allocatable :: facetStart(:)
        integer(kind=intType), allocatable :: facetEnd(:)

        ! Sparse donor halo stencil entries (1..nStencilTotal)
        ! stencilRecvSlot(s): index into flat recvBuf (1..nRecvSlots)
        ! stencilWeight(s): normalized overlap area weight (sum = 1 per face)
        integer(kind=intType), allocatable :: stencilRecvSlot(:)
        real(kind=realType), allocatable :: stencilWeight(:)

        ! Strictly reciprocal supermesh flux facets (1..nFacetsTotal)
        ! facetRecvSlot(m): index into flat recvBuf (1..nRecvSlots)
        ! facetS(3, m): exact reciprocal outward area vector (from local into donor)
        ! facetX(3, m): exact reciprocal 3D facet centroid in local frame
        ! facetRot(3, 3, m): exact donor->local rotation matrix
        ! facetShift(3, m): exact donor->local affine translation (x_loc = R*x_don + shift)
        ! facetPeriodic(m): whether donor->local rotation/shift is active
        ! facetFlipped(m): whether canonical ordering flipped (gf > df)
        ! facetRotAngles/RotCenter/TransVec: static CGNS periodic transform of canonical face a
        integer(kind=intType), allocatable :: facetRecvSlot(:)
        real(kind=realType), allocatable :: facetS(:, :)
        real(kind=realType), allocatable :: facetX(:, :)
        real(kind=realType), allocatable :: facetRot(:, :, :)
        real(kind=realType), allocatable :: facetShift(:, :)
        logical, allocatable :: facetPeriodic(:)
        logical, allocatable :: facetFlipped(:)
        real(kind=realType), allocatable :: facetRotAngles(:, :)
        real(kind=realType), allocatable :: facetRotCenter(:, :)
        real(kind=realType), allocatable :: facetTransVec(:, :)

        ! Unified MPI communication schedules (grouped by rank 0..nProc-1)
        ! Sender side: packs local donor cells (int1, int2, halo1) and face index into sendBuf
        integer(kind=intType) :: nSendSlots = 0
        integer(kind=intType), allocatable :: sendCounts(:)    ! (0:nProc-1)
        integer(kind=intType), allocatable :: sendDispls(:)    ! (0:nProc-1)
        integer(kind=intType), allocatable :: sendBlock(:)     ! (nSendSlots)
        integer(kind=intType), allocatable :: sendFaceID(:)    ! (nSendSlots)
        integer(kind=intType), allocatable :: sendFaceIdx(:, :) ! (3, nSendSlots)
        integer(kind=intType), allocatable :: sendInt1(:, :)   ! (3, nSendSlots)
        integer(kind=intType), allocatable :: sendInt2(:, :)   ! (3, nSendSlots)
        integer(kind=intType), allocatable :: sendHalo1(:, :)  ! (3, nSendSlots)

        ! Receiver side: receives donor cells into recvBuf
        integer(kind=intType) :: nRecvSlots = 0
        integer(kind=intType), allocatable :: recvCounts(:)   ! (0:nProc-1)
        integer(kind=intType), allocatable :: recvDispls(:)   ! (0:nProc-1)

        ! AD geometry seed arrays (forward tangent / reverse adjoint)
        logical :: derivAllocated = .false.
        real(kind=realType), allocatable :: recvFaceCenterd(:, :)
        real(kind=realType), allocatable :: recvResidualSd(:, :)
        real(kind=realType), allocatable :: stencilWeightd(:)
        real(kind=realType), allocatable :: facetSd(:, :)
        real(kind=realType), allocatable :: facetXd(:, :)
    end type ggiLevelType

    type(ggiLevelType), allocatable :: ggiLevels(:)
    logical :: ggiInitialized = .false.

contains

    subroutine allocGGIDeriv(level)
        use constants, only: zero
        implicit none
        integer(kind=intType), intent(in) :: level
        integer(kind=intType) :: nR, nS, nF

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return
        if (ggiLevels(level)%derivAllocated) return

        nR = max(1_intType, ggiLevels(level)%nRecvFaces)
        nS = max(1_intType, ggiLevels(level)%nStencilTotal)
        nF = max(1_intType, ggiLevels(level)%nFacetsTotal)

        allocate (ggiLevels(level)%recvFaceCenterd(3, nR), &
                  ggiLevels(level)%recvResidualSd(3, nR), &
                  ggiLevels(level)%stencilWeightd(nS), &
                  ggiLevels(level)%facetSd(3, nF), &
                  ggiLevels(level)%facetXd(3, nF))

        ggiLevels(level)%recvFaceCenterd = zero
        ggiLevels(level)%recvResidualSd = zero
        ggiLevels(level)%stencilWeightd = zero
        ggiLevels(level)%facetSd = zero
        ggiLevels(level)%facetXd = zero
        ggiLevels(level)%derivAllocated = .true.
    end subroutine allocGGIDeriv

    subroutine zeroGGIDeriv(level)
        use constants, only: zero
        implicit none
        integer(kind=intType), intent(in) :: level

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return
        if (.not. ggiLevels(level)%derivAllocated) return

        ggiLevels(level)%recvFaceCenterd = zero
        ggiLevels(level)%recvResidualSd = zero
        ggiLevels(level)%stencilWeightd = zero
        ggiLevels(level)%facetSd = zero
        ggiLevels(level)%facetXd = zero
    end subroutine zeroGGIDeriv

    subroutine releaseGGIComm()
        implicit none
        if (allocated(ggiLevels)) deallocate (ggiLevels)
        ggiInitialized = .false.
    end subroutine releaseGGIComm

end module ggiCommData
