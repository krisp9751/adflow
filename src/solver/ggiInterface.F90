module ggiInterface
    !
    ! General Grid Interface (GGI) supermesh construction, 2-layer halo
    ! exchange, and strictly flux-conservative reciprocal supermesh-facet
    ! inviscid + viscous flux integration for non-matching abutting (periodic
    ! and non-periodic) CGNS interfaces in ADflow.
    !
    use constants
    implicit none

contains

    subroutine buildGGIComm()
        !
        ! Build strictly reciprocal 2D polygon-clipped supermesh facets,
        ! halo-interpolation stencils, and unified MPI communication tables
        ! for all multigrid levels.
        !
        use block, only: flowDoms
        use ggiCommData, only: ggiLevels, ggiInitialized
        implicit none

        integer(kind=intType) :: level, nLevels

        nLevels = ubound(flowDoms, 2)
        if (allocated(ggiLevels)) then
            call releaseGGIComm()
        end if
        allocate (ggiLevels(nLevels))

        do level = 1, nLevels
            call buildGGICommLevel(level)
        end do
        ggiInitialized = .true.

    end subroutine buildGGIComm

    subroutine releaseGGIComm()
        use ggiCommData, only: ggiLevels, ggiInitialized
        implicit none
        integer(kind=intType) :: lvl

        if (allocated(ggiLevels)) then
            do lvl = 1, size(ggiLevels)
                if (allocated(ggiLevels(lvl)%recvBlock)) deallocate (ggiLevels(lvl)%recvBlock)
                if (allocated(ggiLevels(lvl)%recvFaceID)) deallocate (ggiLevels(lvl)%recvFaceID)
                if (allocated(ggiLevels(lvl)%recvFaceIdx)) deallocate (ggiLevels(lvl)%recvFaceIdx)
                if (allocated(ggiLevels(lvl)%recvInt1)) deallocate (ggiLevels(lvl)%recvInt1)
                if (allocated(ggiLevels(lvl)%recvInt2)) deallocate (ggiLevels(lvl)%recvInt2)
                if (allocated(ggiLevels(lvl)%recvHalo1)) deallocate (ggiLevels(lvl)%recvHalo1)
                if (allocated(ggiLevels(lvl)%recvHalo2)) deallocate (ggiLevels(lvl)%recvHalo2)
                if (allocated(ggiLevels(lvl)%recvRot)) deallocate (ggiLevels(lvl)%recvRot)
                if (allocated(ggiLevels(lvl)%recvPeriodic)) deallocate (ggiLevels(lvl)%recvPeriodic)
                if (allocated(ggiLevels(lvl)%recvHasFacets)) deallocate (ggiLevels(lvl)%recvHasFacets)
                if (allocated(ggiLevels(lvl)%recvFaceCenter)) deallocate (ggiLevels(lvl)%recvFaceCenter)
                if (allocated(ggiLevels(lvl)%recvResidualS)) deallocate (ggiLevels(lvl)%recvResidualS)
                if (allocated(ggiLevels(lvl)%stencilStart)) deallocate (ggiLevels(lvl)%stencilStart)
                if (allocated(ggiLevels(lvl)%stencilEnd)) deallocate (ggiLevels(lvl)%stencilEnd)
                if (allocated(ggiLevels(lvl)%facetStart)) deallocate (ggiLevels(lvl)%facetStart)
                if (allocated(ggiLevels(lvl)%facetEnd)) deallocate (ggiLevels(lvl)%facetEnd)
                if (allocated(ggiLevels(lvl)%stencilRecvSlot)) deallocate (ggiLevels(lvl)%stencilRecvSlot)
                if (allocated(ggiLevels(lvl)%stencilWeight)) deallocate (ggiLevels(lvl)%stencilWeight)
                if (allocated(ggiLevels(lvl)%facetRecvSlot)) deallocate (ggiLevels(lvl)%facetRecvSlot)
                if (allocated(ggiLevels(lvl)%facetS)) deallocate (ggiLevels(lvl)%facetS)
                if (allocated(ggiLevels(lvl)%facetX)) deallocate (ggiLevels(lvl)%facetX)
                if (allocated(ggiLevels(lvl)%facetRot)) deallocate (ggiLevels(lvl)%facetRot)
                if (allocated(ggiLevels(lvl)%facetShift)) deallocate (ggiLevels(lvl)%facetShift)
                if (allocated(ggiLevels(lvl)%facetPeriodic)) deallocate (ggiLevels(lvl)%facetPeriodic)
                if (allocated(ggiLevels(lvl)%facetFlipped)) deallocate (ggiLevels(lvl)%facetFlipped)
                if (allocated(ggiLevels(lvl)%facetRotAngles)) deallocate (ggiLevels(lvl)%facetRotAngles)
                if (allocated(ggiLevels(lvl)%facetRotCenter)) deallocate (ggiLevels(lvl)%facetRotCenter)
                if (allocated(ggiLevels(lvl)%facetTransVec)) deallocate (ggiLevels(lvl)%facetTransVec)
                if (allocated(ggiLevels(lvl)%sendCounts)) deallocate (ggiLevels(lvl)%sendCounts)
                if (allocated(ggiLevels(lvl)%sendDispls)) deallocate (ggiLevels(lvl)%sendDispls)
                if (allocated(ggiLevels(lvl)%sendBlock)) deallocate (ggiLevels(lvl)%sendBlock)
                if (allocated(ggiLevels(lvl)%sendFaceID)) deallocate (ggiLevels(lvl)%sendFaceID)
                if (allocated(ggiLevels(lvl)%sendFaceIdx)) deallocate (ggiLevels(lvl)%sendFaceIdx)
                if (allocated(ggiLevels(lvl)%sendInt1)) deallocate (ggiLevels(lvl)%sendInt1)
                if (allocated(ggiLevels(lvl)%sendInt2)) deallocate (ggiLevels(lvl)%sendInt2)
                if (allocated(ggiLevels(lvl)%sendHalo1)) deallocate (ggiLevels(lvl)%sendHalo1)
                if (allocated(ggiLevels(lvl)%recvCounts)) deallocate (ggiLevels(lvl)%recvCounts)
                if (allocated(ggiLevels(lvl)%recvDispls)) deallocate (ggiLevels(lvl)%recvDispls)
                if (allocated(ggiLevels(lvl)%recvFaceCenterd)) deallocate (ggiLevels(lvl)%recvFaceCenterd)
                if (allocated(ggiLevels(lvl)%recvResidualSd)) deallocate (ggiLevels(lvl)%recvResidualSd)
                if (allocated(ggiLevels(lvl)%stencilWeightd)) deallocate (ggiLevels(lvl)%stencilWeightd)
                if (allocated(ggiLevels(lvl)%facetSd)) deallocate (ggiLevels(lvl)%facetSd)
                if (allocated(ggiLevels(lvl)%facetXd)) deallocate (ggiLevels(lvl)%facetXd)
                ggiLevels(lvl)%derivAllocated = .false.
            end do
            deallocate (ggiLevels)
        end if
        ggiInitialized = .false.

    end subroutine releaseGGIComm

    subroutine setGGIPorosity(level, porVal)
        !
        ! Toggle porI/porJ/porK on all B2BMismatch faces of grid level.
        ! Used to set noFlux during true residual evaluation (residual / blocketteRes)
        ! while keeping normalFlux intact for the ANK ILU preconditioner (block_res_state).
        !
        use block, only: flowDoms
        use ggiCommData, only: ggiLevels, ggiInitialized
        implicit none

        integer(kind=intType), intent(in) :: level
        integer(kind=porType), intent(in) :: porVal

        integer(kind=intType) :: f, blk, ii, jj, kk

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return
        if (.not. ggiLevels(level)%conservativeFlux) return

        do f = 1, ggiLevels(level)%nRecvFaces
            blk = ggiLevels(level)%recvBlock(f)
            ii = ggiLevels(level)%recvFaceIdx(1, f)
            jj = ggiLevels(level)%recvFaceIdx(2, f)
            kk = ggiLevels(level)%recvFaceIdx(3, f)
            select case (ggiLevels(level)%recvFaceID(f))
            case (iMin, iMax)
                flowDoms(blk, level, 1)%porI(ii, jj, kk) = porVal
            case (jMin, jMax)
                flowDoms(blk, level, 1)%porJ(ii, jj, kk) = porVal
            case (kMin, kMax)
                flowDoms(blk, level, 1)%porK(ii, jj, kk) = porVal
            end select
        end do

    end subroutine setGGIPorosity

    subroutine buildGGICommLevel(level)
        use block, only: flowDoms, nDom
        use cgnsGrid, only: cgnsDoms, cgnsNonMatchAbuttingConnType
        use communication, only: adflow_comm_world, myID, nProc
        use ggiCommData, only: ggiLevels
        use utils, only: terminate
        implicit none

        integer(kind=intType), intent(in) :: level

        integer :: ierr
        integer(kind=intType) :: nn, mm, i, j, k, f, df, d, p, sIdx, mIdx, gf
        integer(kind=intType) :: i0, i1, j0, j1, k0, k1, il, jl, kl, ie, je, ke, ib, jb, kb
        integer(kind=intType) :: nLocalFaces, nGlobalFaces, cgnsBlk, connIdx
        integer(kind=intType) :: i1c, j1c, k1c, i2c, j2c, k2c
        integer(kind=intType) :: ih1, jh1, kh1, ih2, jh2, kh2
        integer(kind=intType) :: fi, fj, fk, faceID, bestD
        integer(kind=intType) :: nCapSt, nTotStencil, nCapFac, nTotFacets, rankId, slot
        integer(kind=intType) :: nUncoveredLocal, nUncoveredGlobal, nMaxStLocal, nMaxStGlobal
        integer(kind=intType) :: nWallSnapLocal, nWallSnapGlobal, nFacetsGlobal
        real(kind=realType) :: minCovLocal, maxCovLocal, minCovGlobal, maxCovGlobal
        real(kind=realType) :: minFCovLocal, maxFCovLocal, minFCovGlobal, maxFCovGlobal
        real(kind=realType) :: qR(3, 4), qD(3, 4), qDt(3, 4), sOut(3), cR(3), cDt(3), nR(3), e1(3), e2(3), e1d(3)
        real(kind=realType) :: areaR, areaOv, areaSum, areaD, effDistN, Ld, L1, L2
        real(kind=realType) :: u1Rmin, u1Rmax, u1Dmin, u1Dmax, u2Rmin, u2Rmax, u2Dmin, u2Dmax
        real(kind=realType) :: gap1, gap2, dAniso2, bestDist2
        real(kind=realType) :: rotMat(3, 3), rotCenter(3), transVec(3)
        real(kind=realType) :: facS(3), facX(3), facRot(3, 3), facShift(3), sumFacS(3), sumFacA
        real(kind=realType) :: facAng(3), facCen(3), facTrn(3)
        real(kind=realType) :: locSignedArea, globSignedArea, locAbsArea, globAbsArea
        logical :: isPer, hasFac, facPer, facFlip, usedSnap

        ! Packed face metadata: 17 ints per face
        ! (1)=rank, (2)=localBlock, (3)=cgnsBlock, (4)=bcFaceID, (5)=connIdx,
        ! (6..8)=int1(i,j,k), (9..11)=int2(i,j,k), (12..14)=halo1(i,j,k),
        ! (15..17)=faceIdx(fi,fj,fk)
        integer(kind=intType), allocatable :: locInt(:, :), allInt(:, :)
        ! Packed face quad coords (12 reals) & exact ADflow outward area vector S_out (3 reals)
        real(kind=realType), allocatable :: locXYZ(:, :), allXYZ(:, :)
        real(kind=realType), allocatable :: locSout(:, :), allSout(:, :)
        real(kind=realType), allocatable :: locCov2D(:), allCov2D(:), allBestGap2(:)
        integer(kind=intType), allocatable :: locHalo2(:, :), locFaceIdx(:, :)
        integer, allocatable :: cnts(:), dpls(:), cntsInt(:), dplsInt(:), cntsXYZ(:), dplsXYZ(:), cnts3(:), dpls3(:)

        ! Dynamic buffers for halo stencils & supermesh facets
        integer(kind=intType), allocatable :: tmpStDonor(:), tmpFacDonor(:)
        real(kind=realType), allocatable :: tmpStWeight(:)
        real(kind=realType), allocatable :: tmpFacS(:, :), tmpFacX(:, :), tmpFacRot(:, :, :), tmpFacShift(:, :)
        real(kind=realType), allocatable :: tmpFacAng(:, :), tmpFacCen(:, :), tmpFacTrn(:, :)
        logical, allocatable :: tmpFacPer(:), tmpFacFlip(:)

        ! Per-face candidate arrays
        integer(kind=intType), allocatable :: fDon(:)
        real(kind=realType), allocatable :: fS(:, :), fX(:, :), fRot(:, :, :), fShift(:, :), fArea(:)
        real(kind=realType), allocatable :: fAng(:, :), fCen(:, :), fTrn(:, :)
        logical, allocatable :: fPer(:), fFlip(:)
        integer(kind=intType) :: nFac, maxCand, nThinGlobal

        ! MPI request-exchange buffers (14 ints per unique donor: blk, int1(3), int2(3), halo1(3), faceID, faceIdx(3))
        integer, allocatable :: reqSendCnt(:), reqRecvCnt(:), reqSendDpl(:), reqRecvDpl(:)
        integer(kind=intType), allocatable :: reqSendBuf(:), reqRecvBuf(:)
        integer(kind=intType), allocatable :: rankCursor(:), donorToSlot(:)
        integer(kind=intType) :: totalReqSend, totalReqRecv, cur, u

        type(cgnsNonMatchAbuttingConnType), pointer :: conn

        ! 1. Count local B2BMismatch faces on this grid level
        nLocalFaces = 0
        do nn = 1, nDom
            do mm = 1, flowDoms(nn, level, 1)%nBocos
                if (flowDoms(nn, level, 1)%BCType(mm) /= B2BMismatch) cycle
                i0 = min(flowDoms(nn, level, 1)%inBeg(mm), flowDoms(nn, level, 1)%inEnd(mm))
                i1 = max(flowDoms(nn, level, 1)%inBeg(mm), flowDoms(nn, level, 1)%inEnd(mm))
                j0 = min(flowDoms(nn, level, 1)%jnBeg(mm), flowDoms(nn, level, 1)%jnEnd(mm))
                j1 = max(flowDoms(nn, level, 1)%jnBeg(mm), flowDoms(nn, level, 1)%jnEnd(mm))
                k0 = min(flowDoms(nn, level, 1)%knBeg(mm), flowDoms(nn, level, 1)%knEnd(mm))
                k1 = max(flowDoms(nn, level, 1)%knBeg(mm), flowDoms(nn, level, 1)%knEnd(mm))
                select case (flowDoms(nn, level, 1)%BCFaceID(mm))
                case (iMin, iMax)
                    nLocalFaces = nLocalFaces + max(0_intType, j1 - j0) * max(0_intType, k1 - k0)
                case (jMin, jMax)
                    nLocalFaces = nLocalFaces + max(0_intType, i1 - i0) * max(0_intType, k1 - k0)
                case (kMin, kMax)
                    nLocalFaces = nLocalFaces + max(0_intType, i1 - i0) * max(0_intType, j1 - j0)
                end select
            end do
        end do

        call mpi_allreduce(nLocalFaces, nGlobalFaces, 1, adflow_integer, MPI_SUM, ADflow_comm_world, ierr)
        if (nGlobalFaces == 0) then
            ggiLevels(level)%active = .false.
            ggiLevels(level)%nRecvFaces = 0
            ggiLevels(level)%nFacetsTotal = 0
            return
        end if

        ggiLevels(level)%active = .true.
        ggiLevels(level)%conservativeFlux = .true.
        ggiLevels(level)%nRecvFaces = nLocalFaces

        allocate (locInt(17, max(1_intType, nLocalFaces)), &
                  locXYZ(12, max(1_intType, nLocalFaces)), &
                  locSout(3, max(1_intType, nLocalFaces)), &
                  locHalo2(3, max(1_intType, nLocalFaces)), &
                  locFaceIdx(3, max(1_intType, nLocalFaces)))

        ! 2. Populate local face quad coordinates, exact outward S_out, and cell/halo indices
        f = 0
        do nn = 1, nDom
            il = flowDoms(nn, level, 1)%il
            jl = flowDoms(nn, level, 1)%jl
            kl = flowDoms(nn, level, 1)%kl
            ie = flowDoms(nn, level, 1)%ie
            je = flowDoms(nn, level, 1)%je
            ke = flowDoms(nn, level, 1)%ke
            ib = flowDoms(nn, level, 1)%ib
            jb = flowDoms(nn, level, 1)%jb
            kb = flowDoms(nn, level, 1)%kb
            cgnsBlk = flowDoms(nn, level, 1)%cgnsBlockID

            do mm = 1, flowDoms(nn, level, 1)%nBocos
                if (flowDoms(nn, level, 1)%BCType(mm) /= B2BMismatch) cycle
                faceID = flowDoms(nn, level, 1)%BCFaceID(mm)
                connIdx = -flowDoms(nn, level, 1)%cgnsSubface(mm)

                i0 = min(flowDoms(nn, level, 1)%inBeg(mm), flowDoms(nn, level, 1)%inEnd(mm))
                i1 = max(flowDoms(nn, level, 1)%inBeg(mm), flowDoms(nn, level, 1)%inEnd(mm))
                j0 = min(flowDoms(nn, level, 1)%jnBeg(mm), flowDoms(nn, level, 1)%jnEnd(mm))
                j1 = max(flowDoms(nn, level, 1)%jnBeg(mm), flowDoms(nn, level, 1)%jnEnd(mm))
                k0 = min(flowDoms(nn, level, 1)%knBeg(mm), flowDoms(nn, level, 1)%knEnd(mm))
                k1 = max(flowDoms(nn, level, 1)%knBeg(mm), flowDoms(nn, level, 1)%knEnd(mm))

                select case (faceID)
                case (iMin)
                    do k = k0 + 1, k1
                        do j = j0 + 1, j1
                            f = f + 1
                            qR(:, 1) = flowDoms(nn, level, 1)%x(1, j - 1, k - 1, 1:3)
                            qR(:, 2) = flowDoms(nn, level, 1)%x(1, j, k - 1, 1:3)
                            qR(:, 3) = flowDoms(nn, level, 1)%x(1, j, k, 1:3)
                            qR(:, 4) = flowDoms(nn, level, 1)%x(1, j - 1, k, 1:3)
                            sOut = -flowDoms(nn, level, 1)%si(1, j, k, 1:3)
                            fi = 1; fj = j; fk = k
                            i1c = 2; j1c = j; k1c = k
                            i2c = min(3_intType, il); j2c = j; k2c = k
                            ih1 = 1; jh1 = j; kh1 = k
                            ih2 = 0; jh2 = j; kh2 = k
                            call storeFaceEntry()
                        end do
                    end do
                case (iMax)
                    do k = k0 + 1, k1
                        do j = j0 + 1, j1
                            f = f + 1
                            qR(:, 1) = flowDoms(nn, level, 1)%x(il, j - 1, k - 1, 1:3)
                            qR(:, 2) = flowDoms(nn, level, 1)%x(il, j, k - 1, 1:3)
                            qR(:, 3) = flowDoms(nn, level, 1)%x(il, j, k, 1:3)
                            qR(:, 4) = flowDoms(nn, level, 1)%x(il, j - 1, k, 1:3)
                            sOut = flowDoms(nn, level, 1)%si(il, j, k, 1:3)
                            fi = il; fj = j; fk = k
                            i1c = il; j1c = j; k1c = k
                            i2c = max(2_intType, il - 1); j2c = j; k2c = k
                            ih1 = ie; jh1 = j; kh1 = k
                            ih2 = ib; jh2 = j; kh2 = k
                            call storeFaceEntry()
                        end do
                    end do
                case (jMin)
                    do k = k0 + 1, k1
                        do i = i0 + 1, i1
                            f = f + 1
                            qR(:, 1) = flowDoms(nn, level, 1)%x(i - 1, 1, k - 1, 1:3)
                            qR(:, 2) = flowDoms(nn, level, 1)%x(i, 1, k - 1, 1:3)
                            qR(:, 3) = flowDoms(nn, level, 1)%x(i, 1, k, 1:3)
                            qR(:, 4) = flowDoms(nn, level, 1)%x(i - 1, 1, k, 1:3)
                            sOut = -flowDoms(nn, level, 1)%sj(i, 1, k, 1:3)
                            fi = i; fj = 1; fk = k
                            i1c = i; j1c = 2; k1c = k
                            i2c = i; j2c = min(3_intType, jl); k2c = k
                            ih1 = i; jh1 = 1; kh1 = k
                            ih2 = i; jh2 = 0; kh2 = k
                            call storeFaceEntry()
                        end do
                    end do
                case (jMax)
                    do k = k0 + 1, k1
                        do i = i0 + 1, i1
                            f = f + 1
                            qR(:, 1) = flowDoms(nn, level, 1)%x(i - 1, jl, k - 1, 1:3)
                            qR(:, 2) = flowDoms(nn, level, 1)%x(i, jl, k - 1, 1:3)
                            qR(:, 3) = flowDoms(nn, level, 1)%x(i, jl, k, 1:3)
                            qR(:, 4) = flowDoms(nn, level, 1)%x(i - 1, jl, k, 1:3)
                            sOut = flowDoms(nn, level, 1)%sj(i, jl, k, 1:3)
                            fi = i; fj = jl; fk = k
                            i1c = i; j1c = jl; k1c = k
                            i2c = i; j2c = max(2_intType, jl - 1); k2c = k
                            ih1 = i; jh1 = je; kh1 = k
                            ih2 = i; jh2 = jb; kh2 = k
                            call storeFaceEntry()
                        end do
                    end do
                case (kMin)
                    do j = j0 + 1, j1
                        do i = i0 + 1, i1
                            f = f + 1
                            qR(:, 1) = flowDoms(nn, level, 1)%x(i - 1, j - 1, 1, 1:3)
                            qR(:, 2) = flowDoms(nn, level, 1)%x(i, j - 1, 1, 1:3)
                            qR(:, 3) = flowDoms(nn, level, 1)%x(i, j, 1, 1:3)
                            qR(:, 4) = flowDoms(nn, level, 1)%x(i - 1, j, 1, 1:3)
                            sOut = -flowDoms(nn, level, 1)%sk(i, j, 1, 1:3)
                            fi = i; fj = j; fk = 1
                            i1c = i; j1c = j; k1c = 2
                            i2c = i; j2c = j; k2c = min(3_intType, kl)
                            ih1 = i; jh1 = j; kh1 = 1
                            ih2 = i; jh2 = j; kh2 = 0
                            call storeFaceEntry()
                        end do
                    end do
                case (kMax)
                    do j = j0 + 1, j1
                        do i = i0 + 1, i1
                            f = f + 1
                            qR(:, 1) = flowDoms(nn, level, 1)%x(i - 1, j - 1, kl, 1:3)
                            qR(:, 2) = flowDoms(nn, level, 1)%x(i, j - 1, kl, 1:3)
                            qR(:, 3) = flowDoms(nn, level, 1)%x(i, j, kl, 1:3)
                            qR(:, 4) = flowDoms(nn, level, 1)%x(i - 1, j, kl, 1:3)
                            sOut = flowDoms(nn, level, 1)%sk(i, j, kl, 1:3)
                            fi = i; fj = j; fk = kl
                            i1c = i; j1c = j; k1c = kl
                            i2c = i; j2c = j; k2c = max(2_intType, kl - 1)
                            ih1 = i; jh1 = j; kh1 = ke
                            ih2 = i; jh2 = j; kh2 = kb
                            call storeFaceEntry()
                        end do
                    end do
                end select
            end do
        end do

        ! 3. Gather all B2BMismatch faces across all ranks
        allocate (cnts(0:nProc - 1), dpls(0:nProc - 1), &
                  cntsInt(0:nProc - 1), dplsInt(0:nProc - 1), &
                  cntsXYZ(0:nProc - 1), dplsXYZ(0:nProc - 1), &
                  cnts3(0:nProc - 1), dpls3(0:nProc - 1))
        call mpi_allgather(int(nLocalFaces), 1, MPI_INTEGER, cnts, 1, MPI_INTEGER, ADflow_comm_world, ierr)
        dpls(0) = 0
        do p = 1, nProc - 1
            dpls(p) = dpls(p - 1) + cnts(p - 1)
        end do
        cntsInt = 17 * cnts; dplsInt = 17 * dpls
        cntsXYZ = 12 * cnts; dplsXYZ = 12 * dpls
        cnts3 = 3 * cnts; dpls3 = 3 * dpls

        allocate (allInt(17, nGlobalFaces), allXYZ(12, nGlobalFaces), allSout(3, nGlobalFaces))
        call mpi_allgatherv(locInt, int(17 * nLocalFaces), adflow_integer, &
                            allInt, cntsInt, dplsInt, adflow_integer, ADflow_comm_world, ierr)
        call mpi_allgatherv(locXYZ, int(12 * nLocalFaces), adflow_real, &
                            allXYZ, cntsXYZ, dplsXYZ, adflow_real, ADflow_comm_world, ierr)
        call mpi_allgatherv(locSout, int(3 * nLocalFaces), adflow_real, &
                            allSout, cnts3, dpls3, adflow_real, ADflow_comm_world, ierr)

        ! 4. Allocate receiver arrays and build strictly reciprocal 2D supermesh facets + halo stencils
        allocate (ggiLevels(level)%recvBlock(max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvFaceID(max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvFaceIdx(3, max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvInt1(3, max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvInt2(3, max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvHalo1(3, max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvHalo2(3, max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvRot(3, 3, max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvPeriodic(max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvHasFacets(max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvFaceCenter(3, max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%recvResidualS(3, max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%stencilStart(max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%stencilEnd(max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%facetStart(max(1_intType, nLocalFaces)), &
                  ggiLevels(level)%facetEnd(max(1_intType, nLocalFaces)))

        nCapSt = max(64_intType, 8 * nLocalFaces)
        allocate (tmpStDonor(nCapSt), tmpStWeight(nCapSt))
        nCapFac = max(64_intType, 8 * nLocalFaces)
        allocate (tmpFacDonor(nCapFac), tmpFacS(3, nCapFac), tmpFacX(3, nCapFac), &
                  tmpFacRot(3, 3, nCapFac), tmpFacShift(3, nCapFac), tmpFacPer(nCapFac), &
                  tmpFacFlip(nCapFac), tmpFacAng(3, nCapFac), tmpFacCen(3, nCapFac), tmpFacTrn(3, nCapFac))

        maxCand = 64
        allocate (fDon(maxCand), fS(3, maxCand), fX(3, maxCand), &
                  fRot(3, 3, maxCand), fShift(3, maxCand), fPer(maxCand), fArea(maxCand), &
                  fFlip(maxCand), fAng(3, maxCand), fCen(3, maxCand), fTrn(3, maxCand))

        nTotStencil = 0
        nTotFacets = 0
        nUncoveredLocal = 0
        nWallSnapLocal = 0
        nMaxStLocal = 0
        minCovLocal = 1.0e20_realType
        maxCovLocal = zero
        minFCovLocal = 1.0e20_realType
        maxFCovLocal = zero
        locSignedArea = zero
        locAbsArea = zero

        do f = 1, nLocalFaces
            gf = int(dpls(myID), intType) + f
            ggiLevels(level)%recvBlock(f) = locInt(2, f)
            ggiLevels(level)%recvFaceID(f) = locInt(4, f)
            ggiLevels(level)%recvFaceIdx(:, f) = locFaceIdx(:, f)
            ggiLevels(level)%recvInt1(:, f) = locInt(6:8, f)
            ggiLevels(level)%recvInt2(:, f) = locInt(9:11, f)
            ggiLevels(level)%recvHalo1(:, f) = locInt(12:14, f)
            ggiLevels(level)%recvHalo2(:, f) = locHalo2(:, f)

            cgnsBlk = locInt(3, f)
            connIdx = locInt(5, f)
            conn => cgnsDoms(cgnsBlk)%connNonMatchAbutting(connIdx)
            isPer = conn%periodic
            ggiLevels(level)%recvPeriodic(f) = isPer
            if (isPer) then
                call buildInverseRotMatrix(conn%rotationAngles, rotMat)
                rotCenter = conn%rotationCenter
                transVec = conn%translation
            else
                rotMat = zero
                rotMat(1, 1) = one; rotMat(2, 2) = one; rotMat(3, 3) = one
                rotCenter = zero
                transVec = zero
            end if
            ggiLevels(level)%recvRot(:, :, f) = rotMat

            qR = reshape(locXYZ(:, f), (/3, 4/))
            cR = fourth * (qR(:, 1) + qR(:, 2) + qR(:, 3) + qR(:, 4))
            ggiLevels(level)%recvFaceCenter(:, f) = cR
            sOut = locSout(:, f)
            areaR = sqrt(max(sum(sOut**2), 1.0e-30_realType))

            nFac = 0
            sumFacS = zero
            sumFacA = zero
            usedSnap = .false.

            ! Pure canonical 2D polygon-clipped supermesh facets (strictly non-overlapping & bitwise reciprocal)
            do df = 1, nGlobalFaces
                if (df == gf) cycle
                call computeCanonical2DFacet(gf, df, allInt, allXYZ, allSout, &
                                             hasFac, facS, facX, facRot, facShift, facPer, areaOv, &
                                             facFlip, facAng, facCen, facTrn)

                if (hasFac) then
                    nFac = nFac + 1
                    if (nFac > maxCand) then
                        call growIntArr(fDon, maxCand, 2 * maxCand)
                        call growReal2D(fS, 3_intType, maxCand, 2 * maxCand)
                        call growReal2D(fX, 3_intType, maxCand, 2 * maxCand)
                        call growReal3D(fRot, 3_intType, 3_intType, maxCand, 2 * maxCand)
                        call growReal2D(fShift, 3_intType, maxCand, 2 * maxCand)
                        call growLogArr(fPer, maxCand, 2 * maxCand)
                        call growRealArr(fArea, maxCand, 2 * maxCand)
                        call growLogArr(fFlip, maxCand, 2 * maxCand)
                        call growReal2D(fAng, 3_intType, maxCand, 2 * maxCand)
                        call growReal2D(fCen, 3_intType, maxCand, 2 * maxCand)
                        call growReal2D(fTrn, 3_intType, maxCand, 2 * maxCand)
                        maxCand = 2 * maxCand
                    end if
                    fDon(nFac) = df
                    fS(:, nFac) = facS
                    fX(:, nFac) = facX
                    fRot(:, :, nFac) = facRot
                    fShift(:, nFac) = facShift
                    fPer(nFac) = facPer
                    fArea(nFac) = areaOv
                    fFlip(nFac) = facFlip
                    fAng(:, nFac) = facAng
                    fCen(:, nFac) = facCen
                    fTrn(:, nFac) = facTrn
                    sumFacS = sumFacS + facS
                    sumFacA = sumFacA + areaOv
                    ! Signed area check: +areaOv if gf < df, -areaOv if gf > df -> global sum MUST be 0!
                    if (gf < df) then
                        locSignedArea = locSignedArea + areaOv
                    else
                        locSignedArea = locSignedArea - areaOv
                    end if
                    locAbsArea = locAbsArea + areaOv
                end if
            end do

            if (usedSnap) nWallSnapLocal = nWallSnapLocal + 1

            ! Store exact reciprocal supermesh facets for face f
            ggiLevels(level)%facetStart(f) = nTotFacets + 1
            do i = 1, nFac
                nTotFacets = nTotFacets + 1
                if (nTotFacets > nCapFac) then
                    call growIntArr(tmpFacDonor, nCapFac, 2 * nCapFac)
                    call growReal2D(tmpFacS, 3_intType, nCapFac, 2 * nCapFac)
                    call growReal2D(tmpFacX, 3_intType, nCapFac, 2 * nCapFac)
                    call growReal3D(tmpFacRot, 3_intType, 3_intType, nCapFac, 2 * nCapFac)
                    call growReal2D(tmpFacShift, 3_intType, nCapFac, 2 * nCapFac)
                    call growLogArr(tmpFacPer, nCapFac, 2 * nCapFac)
                    call growLogArr(tmpFacFlip, nCapFac, 2 * nCapFac)
                    call growReal2D(tmpFacAng, 3_intType, nCapFac, 2 * nCapFac)
                    call growReal2D(tmpFacCen, 3_intType, nCapFac, 2 * nCapFac)
                    call growReal2D(tmpFacTrn, 3_intType, nCapFac, 2 * nCapFac)
                    nCapFac = 2 * nCapFac
                end if
                tmpFacDonor(nTotFacets) = fDon(i)
                tmpFacS(:, nTotFacets) = fS(:, i)
                tmpFacX(:, nTotFacets) = fX(:, i)
                tmpFacRot(:, :, nTotFacets) = fRot(:, :, i)
                tmpFacShift(:, nTotFacets) = fShift(:, i)
                tmpFacPer(nTotFacets) = fPer(i)
                tmpFacFlip(nTotFacets) = fFlip(i)
                tmpFacAng(:, nTotFacets) = fAng(:, i)
                tmpFacCen(:, nTotFacets) = fCen(:, i)
                tmpFacTrn(:, nTotFacets) = fTrn(:, i)
            end do
            ggiLevels(level)%facetEnd(f) = nTotFacets

            ! Geometric area closure vector dS = S_out - sum(facetS) (pressure-only GCL closure, 0 mass flux!)
            ggiLevels(level)%recvResidualS(:, f) = sOut - sumFacS

            ! Store normalized halo stencil weights (directly from supermesh facets, with nearest-donor safety net)
            ggiLevels(level)%stencilStart(f) = nTotStencil + 1
            if (nFac > 0 .and. sumFacA > 1.0e-30_realType) then
                ggiLevels(level)%recvHasFacets(f) = .true.
                minFCovLocal = min(minFCovLocal, sumFacA / areaR)
                maxFCovLocal = max(maxFCovLocal, sumFacA / areaR)
                minCovLocal = min(minCovLocal, sumFacA / areaR)
                maxCovLocal = max(maxCovLocal, sumFacA / areaR)
                nMaxStLocal = max(nMaxStLocal, nFac)
                do i = 1, nFac
                    nTotStencil = nTotStencil + 1
                    if (nTotStencil > nCapSt) then
                        call growIntArr(tmpStDonor, nCapSt, 2 * nCapSt)
                        call growRealArr(tmpStWeight, nCapSt, 2 * nCapSt)
                        nCapSt = 2 * nCapSt
                    end if
                    tmpStDonor(nTotStencil) = fDon(i)
                    tmpStWeight(nTotStencil) = fArea(i) / sumFacA
                end do
            else
                ggiLevels(level)%recvHasFacets(f) = .false.
                ! Fallback nearest donor (only for halo interpolation if a degenerate face had 0 facets)
                nUncoveredLocal = nUncoveredLocal + 1
                minFCovLocal = min(minFCovLocal, zero)
                minCovLocal = min(minCovLocal, zero)
                call buildQuadBasis(qR, nR, e1, e2, areaD)
                L1 = max(abs(dot_product(qR(:, 2) - qR(:, 1), e1)), abs(dot_product(qR(:, 3) - qR(:, 4), e1)), 1.0e-12_realType)
                L2 = max(abs(dot_product(qR(:, 4) - qR(:, 1), e2)), abs(dot_product(qR(:, 3) - qR(:, 2), e2)), 1.0e-12_realType)
                if (L2 > L1) then
                    e1d = e1; e1 = e2; e2 = -e1d
                    areaD = L1; L1 = L2; L2 = areaD
                end if
                u1Rmin = min(dot_product(qR(:, 1) - cR, e1), dot_product(qR(:, 2) - cR, e1), &
                             dot_product(qR(:, 3) - cR, e1), dot_product(qR(:, 4) - cR, e1))
                u1Rmax = max(dot_product(qR(:, 1) - cR, e1), dot_product(qR(:, 2) - cR, e1), &
                             dot_product(qR(:, 3) - cR, e1), dot_product(qR(:, 4) - cR, e1))
                u2Rmin = min(dot_product(qR(:, 1) - cR, e2), dot_product(qR(:, 2) - cR, e2), &
                             dot_product(qR(:, 3) - cR, e2), dot_product(qR(:, 4) - cR, e2))
                u2Rmax = max(dot_product(qR(:, 1) - cR, e2), dot_product(qR(:, 2) - cR, e2), &
                             dot_product(qR(:, 3) - cR, e2), dot_product(qR(:, 4) - cR, e2))
                bestD = 0
                bestDist2 = 1.0e30_realType
                do df = 1, nGlobalFaces
                    if (df == gf) cycle
                    if (.not. isDeclaredDonor(gf, df, allInt)) cycle
                    qD = reshape(allXYZ(:, df), (/3, 4/))
                    if (isPer) then
                        do i = 1, 4
                            qDt(:, i) = rotCenter + matmul(rotMat, qD(:, i) - rotCenter - transVec)
                        end do
                    else
                        qDt = qD
                    end if
                    cDt = fourth * (qDt(:, 1) + qDt(:, 2) + qDt(:, 3) + qDt(:, 4))
                    Ld = maxQuadEdge(qDt)
                    effDistN = min(abs(dot_product(cDt - cR, nR)), &
                                   abs(dot_product(qDt(:, 1) - cR, nR)), abs(dot_product(qDt(:, 2) - cR, nR)), &
                                   abs(dot_product(qDt(:, 3) - cR, nR)), abs(dot_product(qDt(:, 4) - cR, nR)))
                    u1Dmin = min(dot_product(qDt(:, 1) - cR, e1), dot_product(qDt(:, 2) - cR, e1), &
                                 dot_product(qDt(:, 3) - cR, e1), dot_product(qDt(:, 4) - cR, e1))
                    u1Dmax = max(dot_product(qDt(:, 1) - cR, e1), dot_product(qDt(:, 2) - cR, e1), &
                                 dot_product(qDt(:, 3) - cR, e1), dot_product(qDt(:, 4) - cR, e1))
                    u2Dmin = min(dot_product(qDt(:, 1) - cR, e2), dot_product(qDt(:, 2) - cR, e2), &
                                 dot_product(qDt(:, 3) - cR, e2), dot_product(qDt(:, 4) - cR, e2))
                    u2Dmax = max(dot_product(qDt(:, 1) - cR, e2), dot_product(qDt(:, 2) - cR, e2), &
                                 dot_product(qDt(:, 3) - cR, e2), dot_product(qDt(:, 4) - cR, e2))
                    gap1 = max(zero, u1Dmin - u1Rmax, u1Rmin - u1Dmax)
                    gap2 = max(zero, u2Dmin - u2Rmax, u2Rmin - u2Dmax)
                    dAniso2 = (gap1 / L1)**2 + (gap2 / max(L2, 1.0e-5_realType))**2 + &
                              (effDistN / max(L1, L2, Ld))**2
                    if (dAniso2 < bestDist2) then
                        bestDist2 = dAniso2
                        bestD = df
                    end if
                end do
                if (bestD == 0) then
                    call terminate("buildGGICommLevel", "No donor face found for B2BMismatch subface!")
                end if
                nTotStencil = nTotStencil + 1
                if (nTotStencil > nCapSt) then
                    call growIntArr(tmpStDonor, nCapSt, 2 * nCapSt)
                    call growRealArr(tmpStWeight, nCapSt, 2 * nCapSt)
                    nCapSt = 2 * nCapSt
                end if
                tmpStDonor(nTotStencil) = bestD
                tmpStWeight(nTotStencil) = one
            end if
            ggiLevels(level)%stencilEnd(f) = nTotStencil
        end do

        ggiLevels(level)%nStencilTotal = nTotStencil
        ggiLevels(level)%nFacetsTotal = nTotFacets

        allocate (ggiLevels(level)%stencilRecvSlot(max(1_intType, nTotStencil)), &
                  ggiLevels(level)%stencilWeight(max(1_intType, nTotStencil)), &
                  ggiLevels(level)%facetRecvSlot(max(1_intType, nTotFacets)), &
                  ggiLevels(level)%facetS(3, max(1_intType, nTotFacets)), &
                  ggiLevels(level)%facetX(3, max(1_intType, nTotFacets)), &
                  ggiLevels(level)%facetRot(3, 3, max(1_intType, nTotFacets)), &
                  ggiLevels(level)%facetShift(3, max(1_intType, nTotFacets)), &
                  ggiLevels(level)%facetPeriodic(max(1_intType, nTotFacets)), &
                  ggiLevels(level)%facetFlipped(max(1_intType, nTotFacets)), &
                  ggiLevels(level)%facetRotAngles(3, max(1_intType, nTotFacets)), &
                  ggiLevels(level)%facetRotCenter(3, max(1_intType, nTotFacets)), &
                  ggiLevels(level)%facetTransVec(3, max(1_intType, nTotFacets)))

        if (nTotStencil > 0) then
            ggiLevels(level)%stencilWeight(1:nTotStencil) = tmpStWeight(1:nTotStencil)
        end if
        if (nTotFacets > 0) then
            ggiLevels(level)%facetS(:, 1:nTotFacets) = tmpFacS(:, 1:nTotFacets)
            ggiLevels(level)%facetX(:, 1:nTotFacets) = tmpFacX(:, 1:nTotFacets)
            ggiLevels(level)%facetRot(:, :, 1:nTotFacets) = tmpFacRot(:, :, 1:nTotFacets)
            ggiLevels(level)%facetShift(:, 1:nTotFacets) = tmpFacShift(:, 1:nTotFacets)
            ggiLevels(level)%facetPeriodic(1:nTotFacets) = tmpFacPer(1:nTotFacets)
            ggiLevels(level)%facetFlipped(1:nTotFacets) = tmpFacFlip(1:nTotFacets)
            ggiLevels(level)%facetRotAngles(:, 1:nTotFacets) = tmpFacAng(:, 1:nTotFacets)
            ggiLevels(level)%facetRotCenter(:, 1:nTotFacets) = tmpFacCen(:, 1:nTotFacets)
            ggiLevels(level)%facetTransVec(:, 1:nTotFacets) = tmpFacTrn(:, 1:nTotFacets)
        end if

        ! 5. Deduplicate all requested global donor faces (from BOTH halo stencils and supermesh facets)
        allocate (donorToSlot(nGlobalFaces))
        donorToSlot = 0
        allocate (ggiLevels(level)%recvCounts(0:nProc - 1), &
                  ggiLevels(level)%recvDispls(0:nProc - 1), &
                  ggiLevels(level)%sendCounts(0:nProc - 1), &
                  ggiLevels(level)%sendDispls(0:nProc - 1))
        ggiLevels(level)%recvCounts = 0

        do sIdx = 1, nTotStencil
            df = tmpStDonor(sIdx)
            if (donorToSlot(df) == 0) then
                donorToSlot(df) = -1
                rankId = allInt(1, df)
                ggiLevels(level)%recvCounts(rankId) = ggiLevels(level)%recvCounts(rankId) + 1
            end if
        end do
        do mIdx = 1, nTotFacets
            df = tmpFacDonor(mIdx)
            if (donorToSlot(df) == 0) then
                donorToSlot(df) = -1
                rankId = allInt(1, df)
                ggiLevels(level)%recvCounts(rankId) = ggiLevels(level)%recvCounts(rankId) + 1
            end if
        end do

        ggiLevels(level)%recvDispls(0) = 0
        do p = 1, nProc - 1
            ggiLevels(level)%recvDispls(p) = ggiLevels(level)%recvDispls(p - 1) + ggiLevels(level)%recvCounts(p - 1)
        end do
        ggiLevels(level)%nRecvSlots = sum(ggiLevels(level)%recvCounts)

        allocate (rankCursor(0:nProc - 1))
        rankCursor = ggiLevels(level)%recvDispls

        ! Pack requested donor cell descriptors (14 ints per unique donor:
        ! blk, int1(3), int2(3), halo1(3), faceID, faceIdx(3))
        totalReqSend = ggiLevels(level)%nRecvSlots
        allocate (reqSendBuf(max(1_intType, 14 * totalReqSend)))
        do df = 1, nGlobalFaces
            if (donorToSlot(df) == -1) then
                rankId = allInt(1, df)
                rankCursor(rankId) = rankCursor(rankId) + 1
                slot = rankCursor(rankId)
                donorToSlot(df) = slot
                cur = 14 * (slot - 1)
                reqSendBuf(cur + 1) = allInt(2, df)          ! donor local block
                reqSendBuf(cur + 2:cur + 4) = allInt(6:8, df)    ! int1
                reqSendBuf(cur + 5:cur + 7) = allInt(9:11, df)   ! int2
                reqSendBuf(cur + 8:cur + 10) = allInt(12:14, df) ! halo1
                reqSendBuf(cur + 11) = allInt(4, df)         ! faceID
                reqSendBuf(cur + 12:cur + 14) = allInt(15:17, df) ! faceIdx
            end if
        end do

        do sIdx = 1, nTotStencil
            ggiLevels(level)%stencilRecvSlot(sIdx) = donorToSlot(tmpStDonor(sIdx))
        end do
        do mIdx = 1, nTotFacets
            ggiLevels(level)%facetRecvSlot(mIdx) = donorToSlot(tmpFacDonor(mIdx))
        end do

        ! Exchange donor request counts & descriptors via Alltoall / Alltoallv
        allocate (reqSendCnt(0:nProc - 1), reqRecvCnt(0:nProc - 1), &
                  reqSendDpl(0:nProc - 1), reqRecvDpl(0:nProc - 1))
        reqSendCnt = int(ggiLevels(level)%recvCounts)
        call mpi_alltoall(reqSendCnt, 1, MPI_INTEGER, reqRecvCnt, 1, MPI_INTEGER, ADflow_comm_world, ierr)
        ggiLevels(level)%sendCounts = int(reqRecvCnt, intType)

        ggiLevels(level)%sendDispls(0) = 0
        do p = 1, nProc - 1
            ggiLevels(level)%sendDispls(p) = ggiLevels(level)%sendDispls(p - 1) + ggiLevels(level)%sendCounts(p - 1)
        end do
        ggiLevels(level)%nSendSlots = sum(ggiLevels(level)%sendCounts)
        totalReqRecv = ggiLevels(level)%nSendSlots

        reqSendCnt = 14 * int(ggiLevels(level)%recvCounts)
        reqSendDpl = 14 * int(ggiLevels(level)%recvDispls)
        reqRecvCnt = 14 * int(ggiLevels(level)%sendCounts)
        reqRecvDpl = 14 * int(ggiLevels(level)%sendDispls)

        allocate (reqRecvBuf(max(1_intType, 14 * totalReqRecv)))
        call mpi_alltoallv(reqSendBuf, reqSendCnt, reqSendDpl, adflow_integer, &
                           reqRecvBuf, reqRecvCnt, reqRecvDpl, adflow_integer, ADflow_comm_world, ierr)

        allocate (ggiLevels(level)%sendBlock(max(1_intType, totalReqRecv)), &
                  ggiLevels(level)%sendFaceID(max(1_intType, totalReqRecv)), &
                  ggiLevels(level)%sendFaceIdx(3, max(1_intType, totalReqRecv)), &
                  ggiLevels(level)%sendInt1(3, max(1_intType, totalReqRecv)), &
                  ggiLevels(level)%sendInt2(3, max(1_intType, totalReqRecv)), &
                  ggiLevels(level)%sendHalo1(3, max(1_intType, totalReqRecv)))
        do u = 1, totalReqRecv
            cur = 14 * (u - 1)
            ggiLevels(level)%sendBlock(u) = reqRecvBuf(cur + 1)
            ggiLevels(level)%sendInt1(1:3, u) = reqRecvBuf(cur + 2:cur + 4)
            ggiLevels(level)%sendInt2(1:3, u) = reqRecvBuf(cur + 5:cur + 7)
            ggiLevels(level)%sendHalo1(1:3, u) = reqRecvBuf(cur + 8:cur + 10)
            ggiLevels(level)%sendFaceID(u) = reqRecvBuf(cur + 11)
            ggiLevels(level)%sendFaceIdx(1:3, u) = reqRecvBuf(cur + 12:cur + 14)
        end do

        ! Diagnostics on rank 0 (including exact global facet area reciprocity check!)
        call mpi_allreduce(nUncoveredLocal, nUncoveredGlobal, 1, adflow_integer, MPI_SUM, ADflow_comm_world, ierr)
        call mpi_allreduce(nWallSnapLocal, nWallSnapGlobal, 1, adflow_integer, MPI_SUM, ADflow_comm_world, ierr)
        call mpi_allreduce(nMaxStLocal, nMaxStGlobal, 1, adflow_integer, MPI_MAX, ADflow_comm_world, ierr)
        call mpi_allreduce(nTotFacets, nFacetsGlobal, 1, adflow_integer, MPI_SUM, ADflow_comm_world, ierr)
        call mpi_allreduce(minFCovLocal, minFCovGlobal, 1, adflow_real, MPI_MIN, ADflow_comm_world, ierr)
        call mpi_allreduce(maxFCovLocal, maxFCovGlobal, 1, adflow_real, MPI_MAX, ADflow_comm_world, ierr)
        call mpi_allreduce(locSignedArea, globSignedArea, 1, adflow_real, MPI_SUM, ADflow_comm_world, ierr)
        call mpi_allreduce(locAbsArea, globAbsArea, 1, adflow_real, MPI_SUM, ADflow_comm_world, ierr)
        if (myID == 0) then
            write (*, '(a,i2,a,i7,a,i7,a,i3,a,f8.5,a,f8.5,a,i5,a,i5,a,es9.2)') &
                "# GGI level ", level, ": faces=", nGlobalFaces, &
                ", facets=", nFacetsGlobal, ", maxSt=", nMaxStGlobal, &
                ", areaCov=[", minFCovGlobal, ", ", maxFCovGlobal, &
                "], wallSnap=", nWallSnapGlobal, ", fallback=", nUncoveredGlobal, &
                ", recipErr=", abs(globSignedArea) / max(globAbsArea, 1.0e-30_realType)
        end if

        deallocate (locInt, locXYZ, locSout, locHalo2, locFaceIdx)
        deallocate (cnts, dpls, cntsInt, dplsInt, cntsXYZ, dplsXYZ, cnts3, dpls3)
        deallocate (allInt, allXYZ, allSout)
        deallocate (tmpStDonor, tmpStWeight, tmpFacDonor, tmpFacS, tmpFacX, tmpFacRot, tmpFacShift, tmpFacPer)
        deallocate (tmpFacFlip, tmpFacAng, tmpFacCen, tmpFacTrn)
        deallocate (fDon, fS, fX, fRot, fShift, fPer, fArea, fFlip, fAng, fCen, fTrn)
        deallocate (donorToSlot, rankCursor, reqSendBuf, reqRecvBuf, reqSendCnt, reqRecvCnt, reqSendDpl, reqRecvDpl)

    contains

        subroutine storeFaceEntry()
            locInt(1, f) = myID
            locInt(2, f) = nn
            locInt(3, f) = cgnsBlk
            locInt(4, f) = faceID
            locInt(5, f) = connIdx
            locInt(6, f) = i1c; locInt(7, f) = j1c; locInt(8, f) = k1c
            locInt(9, f) = i2c; locInt(10, f) = j2c; locInt(11, f) = k2c
            locInt(12, f) = ih1; locInt(13, f) = jh1; locInt(14, f) = kh1
            locInt(15, f) = fi; locInt(16, f) = fj; locInt(17, f) = fk
            locHalo2(1, f) = ih2; locHalo2(2, f) = jh2; locHalo2(3, f) = kh2
            locFaceIdx(1, f) = fi; locFaceIdx(2, f) = fj; locFaceIdx(3, f) = fk
            locXYZ(:, f) = reshape(qR, (/12/))
            locSout(:, f) = sOut
        end subroutine storeFaceEntry

    end subroutine buildGGICommLevel

    ! =========================================================================
    ! 2-layer halo exchange (keeps interior gradients, limiters, SA & ANK PC smooth)
    ! =========================================================================

    subroutine exchangeGGIHalos(level, start, end, commPressure, commVarGamma, &
                                commLamVis, commEddyVis, nLayers)
        use block, only: flowDoms
        use communication, only: adflow_comm_world, myID, nProc
        use ggiCommData, only: ggiLevels, ggiInitialized
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use utils, only: getCorrectForK
        implicit none

        integer(kind=intType), intent(in) :: level, start, end, nLayers
        logical, intent(in) :: commPressure, commVarGamma, commLamVis, commEddyVis

        integer :: ierr, nReq, p
        integer, allocatable :: reqs(:), statuses(:, :)
        integer(kind=intType) :: nVarW, nPerLayer, nPerSlot, sps, u, f, s, blk
        integer(kind=intType) :: i1, j1, k1, i2, j2, k2, iv, off, slot, idx, lyr
        integer(kind=intType) :: idxVx, idxVy, idxVz, idxRho, idxE, idxP, idxG, idxL, idxT
        real(kind=realType), allocatable :: sendBuf(:), recvBuf(:)
        real(kind=realType) :: valL(2, 32), vIn(3), vOut(3), wt, rho, u2, gm1, ps, gam
        logical :: doRotVel, doRecomputeE, correctForK

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return

        nVarW = max(0_intType, end - start + 1)
        nPerLayer = nVarW
        idxP = 0; idxG = 0; idxL = 0; idxT = 0
        if (commPressure) then
            nPerLayer = nPerLayer + 1; idxP = nPerLayer
        end if
        if (commVarGamma) then
            nPerLayer = nPerLayer + 1; idxG = nPerLayer
        end if
        if (commLamVis) then
            nPerLayer = nPerLayer + 1; idxL = nPerLayer
        end if
        if (commEddyVis) then
            nPerLayer = nPerLayer + 1; idxT = nPerLayer
        end if
        if (nPerLayer == 0) return

        nPerSlot = nLayers * nPerLayer

        doRotVel = (start <= ivx .and. end >= ivz)
        idxVx = ivx - start + 1
        idxVy = ivy - start + 1
        idxVz = ivz - start + 1
        idxRho = irho - start + 1
        idxE = irhoE - start + 1
        doRecomputeE = (commPressure .and. start <= irhoE .and. end >= irhoE .and. start <= irho .and. doRotVel)
        correctForK = getCorrectForK()

        allocate (sendBuf(max(1_intType, nPerSlot * ggiLevels(level)%nSendSlots)), &
                  recvBuf(max(1_intType, nPerSlot * ggiLevels(level)%nRecvSlots)), &
                  reqs(2 * nProc), statuses(MPI_STATUS_SIZE, 2 * nProc))

        spectralLoop: do sps = 1, nTimeIntervalsSpectral

            ! 1. Pack local donor interior cells (layer 1 and optionally layer 2)
            do u = 1, ggiLevels(level)%nSendSlots
                blk = ggiLevels(level)%sendBlock(u)
                i1 = ggiLevels(level)%sendInt1(1, u)
                j1 = ggiLevels(level)%sendInt1(2, u)
                k1 = ggiLevels(level)%sendInt1(3, u)
                off = nPerSlot * (u - 1)

                do iv = start, end
                    off = off + 1
                    sendBuf(off) = flowDoms(blk, level, sps)%w(i1, j1, k1, iv)
                end do
                if (commPressure) then
                    off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%p(i1, j1, k1)
                end if
                if (commVarGamma) then
                    off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%gamma(i1, j1, k1)
                end if
                if (commLamVis) then
                    off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rlv(i1, j1, k1)
                end if
                if (commEddyVis) then
                    off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rev(i1, j1, k1)
                end if

                if (nLayers >= 2) then
                    i2 = ggiLevels(level)%sendInt2(1, u)
                    j2 = ggiLevels(level)%sendInt2(2, u)
                    k2 = ggiLevels(level)%sendInt2(3, u)
                    do iv = start, end
                        off = off + 1
                        sendBuf(off) = flowDoms(blk, level, sps)%w(i2, j2, k2, iv)
                    end do
                    if (commPressure) then
                        off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%p(i2, j2, k2)
                    end if
                    if (commVarGamma) then
                        off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%gamma(i2, j2, k2)
                    end if
                    if (commLamVis) then
                        off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rlv(i2, j2, k2)
                    end if
                    if (commEddyVis) then
                        off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rev(i2, j2, k2)
                    end if
                end if
            end do

            ! 2. Non-blocking MPI exchange (direct local copy for self-rank)
            nReq = 0
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%recvCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_irecv(recvBuf(nPerSlot * ggiLevels(level)%recvDispls(p) + 1), &
                                   int(nPerSlot * ggiLevels(level)%recvCounts(p)), adflow_real, &
                                   p, 7100 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%sendCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_isend(sendBuf(nPerSlot * ggiLevels(level)%sendDispls(p) + 1), &
                                   int(nPerSlot * ggiLevels(level)%sendCounts(p)), adflow_real, &
                                   p, 7100 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do

            if (ggiLevels(level)%sendCounts(myID) > 0) then
                i1 = nPerSlot * ggiLevels(level)%sendDispls(myID)
                i2 = nPerSlot * ggiLevels(level)%recvDispls(myID)
                j1 = nPerSlot * ggiLevels(level)%sendCounts(myID)
                recvBuf(i2 + 1:i2 + j1) = sendBuf(i1 + 1:i1 + j1)
            end if

            if (nReq > 0) then
                call mpi_waitall(nReq, reqs(1:nReq), statuses(:, 1:nReq), ierr)
            end if

            ! 3. Accumulate area-weighted donor states into receiver halos
            do f = 1, ggiLevels(level)%nRecvFaces
                blk = ggiLevels(level)%recvBlock(f)
                valL(1:nLayers, 1:nPerLayer) = zero

                do s = ggiLevels(level)%stencilStart(f), ggiLevels(level)%stencilEnd(f)
                    slot = ggiLevels(level)%stencilRecvSlot(s)
                    wt = ggiLevels(level)%stencilWeight(s)
                    off = nPerSlot * (slot - 1)
                    do lyr = 1, nLayers
                        idx = off + (lyr - 1) * nPerLayer
                        valL(lyr, 1:nPerLayer) = valL(lyr, 1:nPerLayer) + &
                            wt * recvBuf(idx + 1:idx + nPerLayer)
                    end do
                end do

                if (doRotVel .and. ggiLevels(level)%recvPeriodic(f)) then
                    do lyr = 1, nLayers
                        vIn(1) = valL(lyr, idxVx)
                        vIn(2) = valL(lyr, idxVy)
                        vIn(3) = valL(lyr, idxVz)
                        vOut = matmul(ggiLevels(level)%recvRot(:, :, f), vIn)
                        valL(lyr, idxVx) = vOut(1)
                        valL(lyr, idxVy) = vOut(2)
                        valL(lyr, idxVz) = vOut(3)
                    end do
                end if

                do lyr = 1, nLayers
                    if (lyr == 1) then
                        i1 = ggiLevels(level)%recvHalo1(1, f)
                        j1 = ggiLevels(level)%recvHalo1(2, f)
                        k1 = ggiLevels(level)%recvHalo1(3, f)
                    else
                        i1 = ggiLevels(level)%recvHalo2(1, f)
                        j1 = ggiLevels(level)%recvHalo2(2, f)
                        k1 = ggiLevels(level)%recvHalo2(3, f)
                    end if

                    do iv = start, end
                        flowDoms(blk, level, sps)%w(i1, j1, k1, iv) = valL(lyr, iv - start + 1)
                    end do
                    if (commPressure) flowDoms(blk, level, sps)%p(i1, j1, k1) = valL(lyr, idxP)
                    if (commVarGamma) flowDoms(blk, level, sps)%gamma(i1, j1, k1) = valL(lyr, idxG)
                    if (commLamVis) flowDoms(blk, level, sps)%rlv(i1, j1, k1) = valL(lyr, idxL)
                    if (commEddyVis) flowDoms(blk, level, sps)%rev(i1, j1, k1) = valL(lyr, idxT)

                    if (doRecomputeE) then
                        rho = flowDoms(blk, level, sps)%w(i1, j1, k1, irho)
                        u2 = flowDoms(blk, level, sps)%w(i1, j1, k1, ivx)**2 + &
                             flowDoms(blk, level, sps)%w(i1, j1, k1, ivy)**2 + &
                             flowDoms(blk, level, sps)%w(i1, j1, k1, ivz)**2
                        ps = flowDoms(blk, level, sps)%p(i1, j1, k1)
                        gam = flowDoms(blk, level, sps)%gamma(i1, j1, k1)
                        gm1 = max(gam - one, 1.0e-6_realType)
                        flowDoms(blk, level, sps)%w(i1, j1, k1, irhoE) = ps / gm1 + half * rho * u2
                        if (correctForK) then
                            flowDoms(blk, level, sps)%w(i1, j1, k1, irhoE) = &
                                flowDoms(blk, level, sps)%w(i1, j1, k1, irhoE) + &
                                rho * flowDoms(blk, level, sps)%w(i1, j1, k1, itu1)
                        end if
                    end if
                end do
            end do

        end do spectralLoop

        deallocate (sendBuf, recvBuf, reqs, statuses)

    end subroutine exchangeGGIHalos

    ! =========================================================================
    ! Strictly Flux-Conservative Supermesh-Facet Flux Integration
    ! =========================================================================

    subroutine addConservativeGGIFluxes(level, dissApprox, viscApprox, rFilIn)
        !
        ! Accumulate strictly conservative inviscid (MUSCL-Roe with moving-grid
        ! velocity sFace) + symmetric viscous fluxes across every reciprocal
        ! supermesh overlap facet directly into dw(i1, j1, k1, 1:nwf).
        !
        ! Guarantees exact machine-precision conservation of mass, energy, and
        ! (rotated) momentum across ALL non-matching periodic and tip-gap GGIs.
        !
        use block, only: flowDoms
        use cgnsGrid, only: cgnsDoms
        use communication, only: adflow_comm_world, myID, nProc
        use flowVarRefState, only: nwf, viscous, eddyModel, timeRef
        use ggiCommData, only: ggiLevels, ggiInitialized
        use inputDiscretization, only: spaceDiscr, limiter
        use inputPhysics, only: prandtl, prandtlTurb
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use iteration, only: groundLevel
        implicit none

        integer(kind=intType), intent(in) :: level
        logical, intent(in) :: dissApprox, viscApprox
        real(kind=realType), intent(in) :: rFilIn

        integer, parameter :: nPack = 27
        integer :: ierr, nReq, p
        integer, allocatable :: reqs(:), statuses(:, :)
        integer(kind=intType) :: sps, u, f, m, blk, cgBlk, slot, off, i1, j1, k1, i2, j2, k2
        real(kind=realType), allocatable :: sendBuf(:), recvBuf(:)
        real(kind=realType) :: stL(nPack), stR(nPack), rotM(3, 3), shiftV(3)
        real(kind=realType) :: wL(5), wR(5), vcL(3), vcR(3), xcL(3), xcR(3)
        real(kind=realType) :: gL(3, 3), gR(3, 3), gRrot(3, 3), gaL(3), gaR(3), gaRrot(3)
        real(kind=realType) :: gamL, gamR, rlvL, rlvR, revL, revR, aaL, aaR
        real(kind=realType) :: sVec(3), xFac(3), dS(3), rotCenterBlk(3), rotRateBlk(3), xxc(3), vGrid(3)
        real(kind=realType) :: sFace, fInv(5), fVisc(4), fTot(5), rblank
        logical :: useSecondOrder, doVisc, isMoving

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return
        if (.not. ggiLevels(level)%conservativeFlux) return

        useSecondOrder = (.not. dissApprox) .and. (level == groundLevel) .and. &
                         ((spaceDiscr /= upwind) .or. (limiter /= firstOrder))
        doVisc = viscous .and. (abs(rFilIn) > thresholdReal)

        allocate (sendBuf(max(1_intType, nPack * ggiLevels(level)%nSendSlots)), &
                  recvBuf(max(1_intType, nPack * ggiLevels(level)%nRecvSlots)), &
                  reqs(2 * nProc), statuses(MPI_STATUS_SIZE, 2 * nProc))

        spectralLoop: do sps = 1, nTimeIntervalsSpectral

            ! 1. Pack donor reconstructed face states & cell gradients
            do u = 1, ggiLevels(level)%nSendSlots
                off = nPack * (u - 1)
                call packCellFluxState(ggiLevels(level)%sendBlock(u), level, sps, &
                                       ggiLevels(level)%sendInt1(:, u), &
                                       ggiLevels(level)%sendInt2(:, u), &
                                       ggiLevels(level)%sendHalo1(:, u), &
                                       useSecondOrder, doVisc, sendBuf(off + 1:off + nPack))
            end do

            ! 2. Non-blocking MPI exchange
            nReq = 0
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%recvCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_irecv(recvBuf(nPack * ggiLevels(level)%recvDispls(p) + 1), &
                                   int(nPack * ggiLevels(level)%recvCounts(p)), adflow_real, &
                                   p, 7200 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%sendCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_isend(sendBuf(nPack * ggiLevels(level)%sendDispls(p) + 1), &
                                   int(nPack * ggiLevels(level)%sendCounts(p)), adflow_real, &
                                   p, 7200 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do

            if (ggiLevels(level)%sendCounts(myID) > 0) then
                i1 = nPack * ggiLevels(level)%sendDispls(myID)
                i2 = nPack * ggiLevels(level)%recvDispls(myID)
                j1 = nPack * ggiLevels(level)%sendCounts(myID)
                recvBuf(i2 + 1:i2 + j1) = sendBuf(i1 + 1:i1 + j1)
            end if

            if (nReq > 0) then
                call mpi_waitall(nReq, reqs(1:nReq), statuses(:, 1:nReq), ierr)
            end if

            ! 3. Evaluate strictly reciprocal fluxes across every local supermesh facet
            do f = 1, ggiLevels(level)%nRecvFaces
                blk = ggiLevels(level)%recvBlock(f)
                i1 = ggiLevels(level)%recvInt1(1, f)
                j1 = ggiLevels(level)%recvInt1(2, f)
                k1 = ggiLevels(level)%recvInt1(3, f)

                rblank = max(real(flowDoms(blk, level, sps)%iblank(i1, j1, k1), realType), zero)
                if (rblank <= zero) cycle

                call packCellFluxState(blk, level, sps, &
                                       ggiLevels(level)%recvInt1(:, f), &
                                       ggiLevels(level)%recvInt2(:, f), &
                                       ggiLevels(level)%recvHalo1(:, f), &
                                       useSecondOrder, doVisc, stL)

                wL = stL(1:5)
                gamL = stL(6)
                rlvL = stL(7)
                revL = stL(8)
                vcL = stL(9:11)
                aaL = stL(12)
                xcL = stL(13:15)
                if (doVisc) then
                    gL(1, :) = stL(16:18)
                    gL(2, :) = stL(19:21)
                    gL(3, :) = stL(22:24)
                    gaL = stL(25:27)
                end if

                isMoving = flowDoms(blk, level, sps)%addGridVelocities
                if (isMoving) then
                    cgBlk = flowDoms(blk, level, sps)%cgnsBlockID
                    rotCenterBlk = cgnsDoms(cgBlk)%rotCenter
                    rotRateBlk = timeRef * cgnsDoms(cgBlk)%rotRate
                end if

                fTot = zero

                do m = ggiLevels(level)%facetStart(f), ggiLevels(level)%facetEnd(f)
                    slot = ggiLevels(level)%facetRecvSlot(m)
                    off = nPack * (slot - 1)
                    stR = recvBuf(off + 1:off + nPack)

                    wR = stR(1:5)
                    gamR = stR(6)
                    rlvR = stR(7)
                    revR = stR(8)
                    vcR = stR(9:11)
                    aaR = stR(12)
                    xcR = stR(13:15)
                    if (doVisc) then
                        gR(1, :) = stR(16:18)
                        gR(2, :) = stR(19:21)
                        gR(3, :) = stR(22:24)
                        gaR = stR(25:27)
                    end if

                    if (ggiLevels(level)%facetPeriodic(m)) then
                        rotM = ggiLevels(level)%facetRot(:, :, m)
                        shiftV = ggiLevels(level)%facetShift(:, m)
                        wR(2:4) = matmul(rotM, wR(2:4))
                        vcR = matmul(rotM, vcR)
                        xcR = matmul(rotM, xcR) + shiftV
                        if (doVisc) then
                            gRrot = matmul(rotM, matmul(gR, transpose(rotM)))
                            gaRrot = matmul(rotM, gaR)
                        end if
                    else
                        if (doVisc) then
                            gRrot = gR
                            gaRrot = gaR
                        end if
                    end if

                    sVec = ggiLevels(level)%facetS(:, m)
                    xFac = ggiLevels(level)%facetX(:, m)
                    if (isMoving) then
                        xxc = xFac - rotCenterBlk
                        vGrid(1) = rotRateBlk(2) * xxc(3) - rotRateBlk(3) * xxc(2)
                        vGrid(2) = rotRateBlk(3) * xxc(1) - rotRateBlk(1) * xxc(3)
                        vGrid(3) = rotRateBlk(1) * xxc(2) - rotRateBlk(2) * xxc(1)
                        sFace = dot_product(vGrid, sVec)
                    else
                        sFace = zero
                    end if

                    call evalFacetRoeFlux(wL, gamL, wR, gamR, sVec, sFace, rFilIn, fInv)
                    fTot = fTot + fInv

                    if (doVisc) then
                        call evalFacetViscousFlux(vcL, aaL, rlvL, revL, gamL, xcL, gL, gaL, &
                                                  vcR, aaR, rlvR, revR, gamR, xcR, gRrot, gaRrot, &
                                                  sVec, rFilIn, eddyModel, prandtl, prandtlTurb, &
                                                  viscApprox, fVisc)
                        fTot(2:5) = fTot(2:5) - fVisc(1:4)
                    end if
                end do

                ! Exact free-stream-preserving (GCL) Euler closure on curved-chord geometric residual dS
                ! (and upwind Roe flux via nearest-donor halo1 for any 0-facet fallback faces).
                dS = ggiLevels(level)%recvResidualS(:, f)
                if (sum(dS**2) > 1.0e-36_realType) then
                    if (isMoving) then
                        xxc = ggiLevels(level)%recvFaceCenter(:, f) - rotCenterBlk
                        vGrid(1) = rotRateBlk(2) * xxc(3) - rotRateBlk(3) * xxc(2)
                        vGrid(2) = rotRateBlk(3) * xxc(1) - rotRateBlk(1) * xxc(3)
                        vGrid(3) = rotRateBlk(1) * xxc(2) - rotRateBlk(2) * xxc(1)
                        sFace = dot_product(vGrid, dS)
                    else
                        sFace = zero
                    end if
                    if (ggiLevels(level)%facetEnd(f) >= ggiLevels(level)%facetStart(f)) then
                        call evalFacetRoeFlux(wL, gamL, wL, gamL, dS, sFace, rFilIn, fInv)
                    else
                        i2 = ggiLevels(level)%recvHalo1(1, f)
                        j2 = ggiLevels(level)%recvHalo1(2, f)
                        k2 = ggiLevels(level)%recvHalo1(3, f)
                        wR(1) = flowDoms(blk, level, sps)%w(i2, j2, k2, irho)
                        wR(2) = flowDoms(blk, level, sps)%w(i2, j2, k2, ivx)
                        wR(3) = flowDoms(blk, level, sps)%w(i2, j2, k2, ivy)
                        wR(4) = flowDoms(blk, level, sps)%w(i2, j2, k2, ivz)
                        wR(5) = flowDoms(blk, level, sps)%p(i2, j2, k2)
                        gamR = flowDoms(blk, level, sps)%gamma(i2, j2, k2)
                        call evalFacetRoeFlux(wL, gamL, wR, gamR, dS, sFace, rFilIn, fInv)
                    end if
                    fTot = fTot + fInv
                end if

                flowDoms(blk, level, sps)%dw(i1, j1, k1, 1:nwf) = &
                    flowDoms(blk, level, sps)%dw(i1, j1, k1, 1:nwf) + fTot(1:nwf) * rblank
            end do

        end do spectralLoop

        deallocate (sendBuf, recvBuf, reqs, statuses)

    end subroutine addConservativeGGIFluxes

    subroutine packCellFluxState(blk, level, sps, int1, int2, halo1, useSecondOrder, doVisc, buf)
        !
        ! Pack 27 reals for one boundary cell (used identically on sender & receiver
        ! sides to guarantee exact bitwise flux reciprocity):
        !   1..5  : face-reconstructed primitives (rho, vx, vy, vz, p)
        !   6..8  : gamma, rlv, rev
        !   9..11 : cell-center velocities (vx, vy, vz)
        !   12    : cell-center speed of sound squared aa = gamma*p/rho
        !   13..15: cell-center coordinates xc(1:3)
        !   16..24: cell-center Green-Gauss velocity gradients (gu(3), gv(3), gw(3))
        !   25..27: cell-center Green-Gauss speed-of-sound-squared gradient (ga2(3))
        !
        use block, only: flowDoms
        implicit none

        integer(kind=intType), intent(in) :: blk, level, sps
        integer(kind=intType), intent(in) :: int1(3), int2(3), halo1(3)
        logical, intent(in) :: useSecondOrder, doVisc
        real(kind=realType), intent(out) :: buf(27)

        integer(kind=intType) :: i1, j1, k1, i2, j2, k2, ih, jh, kh, c
        real(kind=realType) :: w1(5), w2(5), wh(5), wf(5), d1, d2, phi
        real(kind=realType) :: inv2Vol, aip, aim, ajp, ajm, akp, akm
        real(kind=realType) :: sip(3), sim(3), sjp(3), sjm(3), skp(3), skm(3)

        i1 = int1(1); j1 = int1(2); k1 = int1(3)
        i2 = int2(1); j2 = int2(2); k2 = int2(3)
        ih = halo1(1); jh = halo1(2); kh = halo1(3)

        w1(1) = flowDoms(blk, level, sps)%w(i1, j1, k1, irho)
        w1(2) = flowDoms(blk, level, sps)%w(i1, j1, k1, ivx)
        w1(3) = flowDoms(blk, level, sps)%w(i1, j1, k1, ivy)
        w1(4) = flowDoms(blk, level, sps)%w(i1, j1, k1, ivz)
        w1(5) = flowDoms(blk, level, sps)%p(i1, j1, k1)

        if (useSecondOrder) then
            w2(1) = flowDoms(blk, level, sps)%w(i2, j2, k2, irho)
            w2(2) = flowDoms(blk, level, sps)%w(i2, j2, k2, ivx)
            w2(3) = flowDoms(blk, level, sps)%w(i2, j2, k2, ivy)
            w2(4) = flowDoms(blk, level, sps)%w(i2, j2, k2, ivz)
            w2(5) = flowDoms(blk, level, sps)%p(i2, j2, k2)

            wh(1) = flowDoms(blk, level, sps)%w(ih, jh, kh, irho)
            wh(2) = flowDoms(blk, level, sps)%w(ih, jh, kh, ivx)
            wh(3) = flowDoms(blk, level, sps)%w(ih, jh, kh, ivy)
            wh(4) = flowDoms(blk, level, sps)%w(ih, jh, kh, ivz)
            wh(5) = flowDoms(blk, level, sps)%p(ih, jh, kh)

            do c = 1, 5
                d1 = w1(c) - w2(c)
                d2 = wh(c) - w1(c)
                phi = max(zero, (two * d1 * d2 + 1.0e-20_realType) / (d1 * d1 + d2 * d2 + 1.0e-20_realType))
                wf(c) = w1(c) + fourth * phi * (d1 + d2)
            end do
            if (wf(1) <= 0.1_realType * w1(1) .or. wf(5) <= 0.1_realType * w1(5)) then
                wf = w1
            end if
        else
            wf = w1
        end if

        buf(1:5) = wf
        buf(6) = flowDoms(blk, level, sps)%gamma(i1, j1, k1)
        buf(7) = flowDoms(blk, level, sps)%rlv(i1, j1, k1)
        buf(8) = flowDoms(blk, level, sps)%rev(i1, j1, k1)
        buf(9:11) = w1(2:4)
        buf(12) = buf(6) * w1(5) / max(w1(1), 1.0e-20_realType)

        ! Cell center coordinates (average of 8 hex nodes)
        buf(13:15) = eighth * ( &
            flowDoms(blk, level, sps)%x(i1 - 1, j1 - 1, k1 - 1, 1:3) + &
            flowDoms(blk, level, sps)%x(i1,     j1 - 1, k1 - 1, 1:3) + &
            flowDoms(blk, level, sps)%x(i1 - 1, j1,     k1 - 1, 1:3) + &
            flowDoms(blk, level, sps)%x(i1,     j1,     k1 - 1, 1:3) + &
            flowDoms(blk, level, sps)%x(i1 - 1, j1 - 1, k1,     1:3) + &
            flowDoms(blk, level, sps)%x(i1,     j1 - 1, k1,     1:3) + &
            flowDoms(blk, level, sps)%x(i1 - 1, j1,     k1,     1:3) + &
            flowDoms(blk, level, sps)%x(i1,     j1,     k1,     1:3))

        if (doVisc) then
            inv2Vol = half / max(flowDoms(blk, level, sps)%vol(i1, j1, k1), 1.0e-30_realType)
            sip = flowDoms(blk, level, sps)%si(i1, j1, k1, 1:3)
            sim = flowDoms(blk, level, sps)%si(i1 - 1, j1, k1, 1:3)
            sjp = flowDoms(blk, level, sps)%sj(i1, j1, k1, 1:3)
            sjm = flowDoms(blk, level, sps)%sj(i1, j1 - 1, k1, 1:3)
            skp = flowDoms(blk, level, sps)%sk(i1, j1, k1, 1:3)
            skm = flowDoms(blk, level, sps)%sk(i1, j1, k1 - 1, 1:3)

            buf(16:18) = inv2Vol * ( &
                flowDoms(blk, level, sps)%w(i1 + 1, j1, k1, ivx) * sip - flowDoms(blk, level, sps)%w(i1 - 1, j1, k1, ivx) * sim + &
                flowDoms(blk, level, sps)%w(i1, j1 + 1, k1, ivx) * sjp - flowDoms(blk, level, sps)%w(i1, j1 - 1, k1, ivx) * sjm + &
                flowDoms(blk, level, sps)%w(i1, j1, k1 + 1, ivx) * skp - flowDoms(blk, level, sps)%w(i1, j1, k1 - 1, ivx) * skm)
            buf(19:21) = inv2Vol * ( &
                flowDoms(blk, level, sps)%w(i1 + 1, j1, k1, ivy) * sip - flowDoms(blk, level, sps)%w(i1 - 1, j1, k1, ivy) * sim + &
                flowDoms(blk, level, sps)%w(i1, j1 + 1, k1, ivy) * sjp - flowDoms(blk, level, sps)%w(i1, j1 - 1, k1, ivy) * sjm + &
                flowDoms(blk, level, sps)%w(i1, j1, k1 + 1, ivy) * skp - flowDoms(blk, level, sps)%w(i1, j1, k1 - 1, ivy) * skm)
            buf(22:24) = inv2Vol * ( &
                flowDoms(blk, level, sps)%w(i1 + 1, j1, k1, ivz) * sip - flowDoms(blk, level, sps)%w(i1 - 1, j1, k1, ivz) * sim + &
                flowDoms(blk, level, sps)%w(i1, j1 + 1, k1, ivz) * sjp - flowDoms(blk, level, sps)%w(i1, j1 - 1, k1, ivz) * sjm + &
                flowDoms(blk, level, sps)%w(i1, j1, k1 + 1, ivz) * skp - flowDoms(blk, level, sps)%w(i1, j1, k1 - 1, ivz) * skm)

            aip = flowDoms(blk, level, sps)%gamma(i1 + 1, j1, k1) * flowDoms(blk, level, sps)%p(i1 + 1, j1, k1) / &
                  max(flowDoms(blk, level, sps)%w(i1 + 1, j1, k1, irho), 1.0e-20_realType)
            aim = flowDoms(blk, level, sps)%gamma(i1 - 1, j1, k1) * flowDoms(blk, level, sps)%p(i1 - 1, j1, k1) / &
                  max(flowDoms(blk, level, sps)%w(i1 - 1, j1, k1, irho), 1.0e-20_realType)
            ajp = flowDoms(blk, level, sps)%gamma(i1, j1 + 1, k1) * flowDoms(blk, level, sps)%p(i1, j1 + 1, k1) / &
                  max(flowDoms(blk, level, sps)%w(i1, j1 + 1, k1, irho), 1.0e-20_realType)
            ajm = flowDoms(blk, level, sps)%gamma(i1, j1 - 1, k1) * flowDoms(blk, level, sps)%p(i1, j1 - 1, k1) / &
                  max(flowDoms(blk, level, sps)%w(i1, j1 - 1, k1, irho), 1.0e-20_realType)
            akp = flowDoms(blk, level, sps)%gamma(i1, j1, k1 + 1) * flowDoms(blk, level, sps)%p(i1, j1, k1 + 1) / &
                  max(flowDoms(blk, level, sps)%w(i1, j1, k1 + 1, irho), 1.0e-20_realType)
            akm = flowDoms(blk, level, sps)%gamma(i1, j1, k1 - 1) * flowDoms(blk, level, sps)%p(i1, j1, k1 - 1) / &
                  max(flowDoms(blk, level, sps)%w(i1, j1, k1 - 1, irho), 1.0e-20_realType)

            buf(25:27) = inv2Vol * (aip * sip - aim * sim + ajp * sjp - ajm * sjm + akp * skp - akm * skm)
        else
            buf(16:27) = zero
        end if

    end subroutine packCellFluxState

    subroutine evalFacetRoeFlux(wL, gamL, wR, gamR, sVec, sFace, rFilIn, flux)
        !
        ! Exact ALE central + Roe upwind flux matching ADflow's inviscidCentralFlux +
        ! inviscidUpwindFlux (fluxes.F90:2350-2501). Strictly antisymmetric under
        ! (wL, wR, sVec, sFace) -> (wR, wL, -sVec, -sFace).
        !
        implicit none
        real(kind=realType), intent(in) :: wL(5), gamL, wR(5), gamR, sVec(3), sFace, rFilIn
        real(kind=realType), intent(out) :: flux(5)

        real(kind=realType) :: area, invA, nx, ny, nz, rFace, gamF, gm1
        real(kind=realType) :: rhoL, uL, vL, wvL, pL, EtL, vnL, qL, rqL
        real(kind=realType) :: rhoR, uR, vR, wvR, pR, EtR, vnR, qR, rqR, pAvg
        real(kind=realType) :: zL, zR, invZ, uAvg, vAvg, wAvg, hAvg, alphaAvg, a2Avg, aAvg
        real(kind=realType) :: unAvg, ovaAvg, ova2Avg, eta, lam1, lam2, lam3, tmp
        real(kind=realType) :: dr, dru, drv, drw, drE, abv1, abv2, abv3, abv4, abv5, abv6, abv7, pf

        area = sqrt(sVec(1)**2 + sVec(2)**2 + sVec(3)**2)
        if (area <= 1.0e-30_realType) then
            flux = zero
            return
        end if

        invA = one / area
        nx = sVec(1) * invA; ny = sVec(2) * invA; nz = sVec(3) * invA
        rFace = sFace * invA

        gamF = half * (gamL + gamR)
        gm1 = max(gamF - one, 1.0e-6_realType)

        rhoL = max(wL(1), 1.0e-15_realType); uL = wL(2); vL = wL(3); wvL = wL(4); pL = max(wL(5), 1.0e-15_realType)
        rhoR = max(wR(1), 1.0e-15_realType); uR = wR(2); vR = wR(3); wvR = wR(4); pR = max(wR(5), 1.0e-15_realType)

        EtL = pL / gm1 + half * rhoL * (uL * uL + vL * vL + wvL * wvL)
        EtR = pR / gm1 + half * rhoR * (uR * uR + vR * vR + wvR * wvR)

        ! Central ALE Euler flux
        vnL = uL * sVec(1) + vL * sVec(2) + wvL * sVec(3)
        vnR = uR * sVec(1) + vR * sVec(2) + wvR * sVec(3)
        qL = half * (vnL - sFace)
        qR = half * (vnR - sFace)
        rqL = rhoL * qL
        rqR = rhoR * qR
        pAvg = half * (pL + pR)

        flux(1) = rqL + rqR
        flux(2) = rqL * uL + rqR * uR + pAvg * sVec(1)
        flux(3) = rqL * vL + rqR * vR + pAvg * sVec(2)
        flux(4) = rqL * wvL + rqR * wvR + pAvg * sVec(3)
        flux(5) = qL * EtL + qR * EtR + half * (vnL * pL + vnR * pR)

        ! Roe dissipation (matching ADflow fluxes.F90:2350-2501)
        pf = half * rFilIn
        if (abs(pf) <= thresholdReal) return

        zL = sqrt(rhoL)
        zR = sqrt(rhoR)
        invZ = one / (zL + zR)

        dr = rhoR - rhoL
        dru = rhoR * uR - rhoL * uL
        drv = rhoR * vR - rhoL * vL
        drw = rhoR * wvR - rhoL * wvL
        drE = EtR - EtL

        uAvg = invZ * (zL * uL + zR * uR)
        vAvg = invZ * (zL * vL + zR * vR)
        wAvg = invZ * (zL * wvL + zR * wvR)
        hAvg = invZ * ((EtL + pL) / zL + (EtR + pR) / zR)

        alphaAvg = half * (uAvg * uAvg + vAvg * vAvg + wAvg * wAvg)
        a2Avg = max(abs(gm1 * (hAvg - alphaAvg)), 1.0e-20_realType)
        aAvg = sqrt(a2Avg)
        unAvg = uAvg * nx + vAvg * ny + wAvg * nz
        ovaAvg = one / aAvg
        ova2Avg = one / a2Avg

        eta = half * (abs((uL - uR) * nx + (vL - vR) * ny + (wvL - wvR) * nz) + &
                      abs(sqrt(gamF * pL / rhoL) - sqrt(gamF * pR / rhoR)))

        lam1 = abs(unAvg - rFace + aAvg)
        lam2 = abs(unAvg - rFace - aAvg)
        lam3 = abs(unAvg - rFace)

        tmp = two * eta
        if (eta > 1.0e-20_realType) then
            if (lam1 < tmp) lam1 = eta + fourth * lam1 * lam1 / eta
            if (lam2 < tmp) lam2 = eta + fourth * lam2 * lam2 / eta
            if (lam3 < tmp) lam3 = eta + fourth * lam3 * lam3 / eta
        end if

        lam1 = lam1 * area
        lam2 = lam2 * area
        lam3 = lam3 * area

        abv1 = half * (lam1 + lam2)
        abv2 = half * (lam1 - lam2)
        abv3 = abv1 - lam3
        abv4 = gm1 * (alphaAvg * dr - uAvg * dru - vAvg * drv - wAvg * drw + drE)
        abv5 = nx * dru + ny * drv + nz * drw - unAvg * dr
        abv6 = abv3 * abv4 * ova2Avg + abv2 * abv5 * ovaAvg
        abv7 = abv2 * abv4 * ovaAvg + abv3 * abv5

        flux(1) = flux(1) - pf * (lam3 * dr + abv6)
        flux(2) = flux(2) - pf * (lam3 * dru + uAvg * abv6 + nx * abv7)
        flux(3) = flux(3) - pf * (lam3 * drv + vAvg * abv6 + ny * abv7)
        flux(4) = flux(4) - pf * (lam3 * drw + wAvg * abv6 + nz * abv7)
        flux(5) = flux(5) - pf * (lam3 * drE + hAvg * abv6 + unAvg * abv7)

    end subroutine evalFacetRoeFlux

    subroutine evalFacetViscousFlux(vcL, aaL, rlvL, revL, gamL, xcL, gL, gaL, &
                                    vcR, aaR, rlvR, revR, gamR, xcR, gR, gaR, &
                                    sVec, rFilIn, eddyModelIn, prLam, prTurb, &
                                    viscApprox, fVisc)
        !
        ! Strictly symmetric viscous momentum & energy flux matching ADflow's
        ! viscousFlux sign & normal-gradient correction (fluxes.F90:3206-3425).
        ! Swapping (L <-> R) and negating sVec negates fVisc to machine precision!
        !
        implicit none
        real(kind=realType), intent(in) :: vcL(3), aaL, rlvL, revL, gamL, xcL(3), gL(3, 3), gaL(3)
        real(kind=realType), intent(in) :: vcR(3), aaR, rlvR, revR, gamR, xcR(3), gR(3, 3), gaR(3)
        real(kind=realType), intent(in) :: sVec(3), rFilIn, prLam, prTurb
        logical, intent(in) :: eddyModelIn, viscApprox
        real(kind=realType), intent(out) :: fVisc(4)

        real(kind=realType) :: mul, mue, mut, gm1, heatCoef
        real(kind=realType) :: G(3, 3), qg(3), dx(3), ds2, invDs, es(3), corr, fracDiv
        real(kind=realType) :: tauxx, tauyy, tauzz, tauxy, tauxz, tauyz, ubar, vbar, wbar, qx, qy, qz

        mul = half * rFilIn * (rlvL + rlvR)
        if (eddyModelIn) then
            mue = half * rFilIn * (revL + revR)
        else
            mue = zero
        end if
        mut = mul + mue

        gm1 = max(half * (gamL + gamR) - one, 1.0e-6_realType)
        heatCoef = mul / (prLam * gm1) + mue / (prTurb * gm1)

        dx = xcR - xcL
        ds2 = dx(1)**2 + dx(2)**2 + dx(3)**2
        if (ds2 > 1.0e-30_realType) then
            invDs = one / sqrt(ds2)
            es = dx * invDs
        else
            invDs = zero
            es = zero
        end if

        if (viscApprox) then
            ! Thin-layer normal-only approximation (matching viscousFluxApprox)
            G(1, :) = (vcR(1) - vcL(1)) * invDs * es
            G(2, :) = (vcR(2) - vcL(2)) * invDs * es
            G(3, :) = (vcR(3) - vcL(3)) * invDs * es
            qg = -(aaR - aaL) * invDs * es
        else
            G = half * (gL + gR)
            qg = -half * (gaL + gaR) ! q = -heatCoef * grad(a^2), matching fluxes.F90
            if (invDs > zero) then
                corr = dot_product(G(1, :), es) - (vcR(1) - vcL(1)) * invDs
                G(1, :) = G(1, :) - corr * es
                corr = dot_product(G(2, :), es) - (vcR(2) - vcL(2)) * invDs
                G(2, :) = G(2, :) - corr * es
                corr = dot_product(G(3, :), es) - (vcR(3) - vcL(3)) * invDs
                G(3, :) = G(3, :) - corr * es
                corr = dot_product(qg, es) + (aaR - aaL) * invDs
                qg = qg - corr * es
            end if
        end if

        fracDiv = two * third * (G(1, 1) + G(2, 2) + G(3, 3))
        tauxx = mut * (two * G(1, 1) - fracDiv)
        tauyy = mut * (two * G(2, 2) - fracDiv)
        tauzz = mut * (two * G(3, 3) - fracDiv)
        tauxy = mut * (G(1, 2) + G(2, 1))
        tauxz = mut * (G(1, 3) + G(3, 1))
        tauyz = mut * (G(2, 3) + G(3, 2))

        qx = heatCoef * qg(1)
        qy = heatCoef * qg(2)
        qz = heatCoef * qg(3)

        ubar = half * (vcL(1) + vcR(1))
        vbar = half * (vcL(2) + vcR(2))
        wbar = half * (vcL(3) + vcR(3))

        fVisc(1) = tauxx * sVec(1) + tauxy * sVec(2) + tauxz * sVec(3)
        fVisc(2) = tauxy * sVec(1) + tauyy * sVec(2) + tauyz * sVec(3)
        fVisc(3) = tauxz * sVec(1) + tauyz * sVec(2) + tauzz * sVec(3)
        fVisc(4) = (ubar * tauxx + vbar * tauxy + wbar * tauxz - qx) * sVec(1) + &
                   (ubar * tauxy + vbar * tauyy + wbar * tauyz - qy) * sVec(2) + &
                   (ubar * tauxz + vbar * tauyz + wbar * tauzz - qz) * sVec(3)

    end subroutine evalFacetViscousFlux

    ! =========================================================================
    ! Strictly Canonical Reciprocal Supermesh Geometry Helpers
    ! =========================================================================

    logical function isDeclaredDonor(gf, df, allInt) result(ok)
        use cgnsGrid, only: cgnsDoms, cgnsNonMatchAbuttingConnType
        implicit none
        integer(kind=intType), intent(in) :: gf, df, allInt(:, :)

        integer(kind=intType) :: cgBlk, cIdx, dBlk, dFaceID, dCIdx, d, ax, nOv
        integer(kind=intType) :: dRMin(3), dRMax(3), rDMin(3), rDMax(3)
        type(cgnsNonMatchAbuttingConnType), pointer :: conn, dConn

        ok = .false.
        cgBlk = allInt(3, gf); cIdx = allInt(5, gf)
        dBlk = allInt(3, df); dFaceID = allInt(4, df); dCIdx = allInt(5, df)

        conn => cgnsDoms(cgBlk)%connNonMatchAbutting(cIdx)
        dConn => cgnsDoms(dBlk)%connNonMatchAbutting(dCIdx)
        dRMin = (/min(dConn%iBeg, dConn%iEnd), min(dConn%jBeg, dConn%jEnd), min(dConn%kBeg, dConn%kEnd)/)
        dRMax = (/max(dConn%iBeg, dConn%iEnd), max(dConn%jBeg, dConn%jEnd), max(dConn%kBeg, dConn%kEnd)/)

        do d = 1, conn%nDonorBlocks
            if (dBlk == conn%donorBlocks(d) .and. dFaceID == conn%donorFaceIDs(d)) then
                rDMin = conn%donorRanges(:, 1, d)
                rDMax = conn%donorRanges(:, 2, d)
                nOv = 0
                do ax = 1, 3
                    if (rDMin(ax) == rDMax(ax)) then
                        if (dRMin(ax) == rDMin(ax) .and. dRMax(ax) == rDMax(ax)) nOv = nOv + 1
                    else
                        if (min(dRMax(ax), rDMax(ax)) > max(dRMin(ax), rDMin(ax))) nOv = nOv + 1
                    end if
                end do
                if (nOv == 3) then
                    ok = .true.
                    return
                end if
            end if
        end do
    end function isDeclaredDonor

    subroutine extractFaceQuadAndSout(blk, level, sps, faceID, faceIdx, qOut, sOut)
        use block, only: flowDoms
        implicit none

        integer(kind=intType), intent(in) :: blk, level, sps, faceID, faceIdx(3)
        real(kind=realType), intent(out) :: qOut(3, 4), sOut(3)

        integer(kind=intType) :: fi, fj, fk

        fi = faceIdx(1); fj = faceIdx(2); fk = faceIdx(3)
        select case (faceID)
        case (iMin)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi, fj,     fk - 1, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi, fj,     fk,     1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi, fj - 1, fk,     1:3)
            sOut = -flowDoms(blk, level, sps)%si(fi, fj, fk, 1:3)
        case (iMax)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi, fj,     fk - 1, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi, fj,     fk,     1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi, fj - 1, fk,     1:3)
            sOut = flowDoms(blk, level, sps)%si(fi, fj, fk, 1:3)
        case (jMin)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi,     fj, fk - 1, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi,     fj, fk,     1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi - 1, fj, fk,     1:3)
            sOut = -flowDoms(blk, level, sps)%sj(fi, fj, fk, 1:3)
        case (jMax)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi,     fj, fk - 1, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi,     fj, fk,     1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi - 1, fj, fk,     1:3)
            sOut = flowDoms(blk, level, sps)%sj(fi, fj, fk, 1:3)
        case (kMin)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi,     fj - 1, fk, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi,     fj,     fk, 1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi - 1, fj,     fk, 1:3)
            sOut = -flowDoms(blk, level, sps)%sk(fi, fj, fk, 1:3)
        case (kMax)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi,     fj - 1, fk, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi,     fj,     fk, 1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi - 1, fj,     fk, 1:3)
            sOut = flowDoms(blk, level, sps)%sk(fi, fj, fk, 1:3)
        end select
    end subroutine extractFaceQuadAndSout

    subroutine evalCanonical2DFacetGeom(qR, sR, qD, sD, flipped, facPer, rotAngles, cRot, tVec, &
                                        facS, facX, areaOv)
        !
        ! Smooth, fixed-topology canonical 2D polygon-clipped supermesh facet geometry.
        ! Used identically by buildGGICommLevel, updateGGIGeometry, and AD (_d/_b).
        !
        implicit none

        real(kind=realType), intent(in) :: qR(3, 4), sR(3), qD(3, 4), sD(3)
        logical, intent(in) :: flipped, facPer
        real(kind=realType), intent(in) :: rotAngles(3), cRot(3), tVec(3)
        real(kind=realType), intent(out) :: facS(3), facX(3), areaOv

        integer(kind=intType) :: i
        real(kind=realType) :: qA(3, 4), qB(3, 4), qBt(3, 4), sA(3), sB(3), sBt(3)
        real(kind=realType) :: areaA, areaB, nA(3), nBt(3), nAB(3), normN, cA(3), cBt(3)
        real(kind=realType) :: e1(3), e2(3), cent2D(2), xAB(3), sAB(3)
        real(kind=realType) :: Rba(3, 3), Rab(3, 3)
        real(kind=realType) :: angNorm, axHat(3), erA(3), etA(3), rA, zA, nDotEt, cosTh, dz, dr, dth
        real(kind=realType) :: pA2(2, 4), pB2(2, 4), rel(3), rVec(3), areaMerid
        logical :: useMerid

        facS = zero; facX = zero; areaOv = zero

        if (.not. flipped) then
            qA = qR; sA = sR; qB = qD; sB = sD
        else
            qA = qD; sA = sD; qB = qR; sB = sR
        end if

        if (facPer) then
            call buildInverseRotMatrix(rotAngles, Rba)
            do i = 1, 4
                qBt(:, i) = cRot + matmul(Rba, qB(:, i) - cRot - tVec)
            end do
            sBt = matmul(Rba, sB)
        else
            Rba = zero; Rba(1, 1) = one; Rba(2, 2) = one; Rba(3, 3) = one
            qBt = qB
            sBt = sB
        end if

        areaA = sqrt(sum(sA**2))
        areaB = sqrt(sum(sBt**2))
        if (areaA <= 1.0e-30_realType .or. areaB <= 1.0e-30_realType) return

        nA = sA / areaA
        nBt = sBt / areaB
        nAB = nA - nBt
        normN = sqrt(sum(nAB**2))
        if (normN <= 1.0e-20_realType) return
        nAB = nAB / normN

        cA = fourth * (qA(:, 1) + qA(:, 2) + qA(:, 3) + qA(:, 4))
        cBt = fourth * (qBt(:, 1) + qBt(:, 2) + qBt(:, 3) + qBt(:, 4))

        useMerid = .false.
        if (facPer) then
            angNorm = sqrt(sum(rotAngles**2))
            if (angNorm > 1.0e-12_realType) then
                axHat = rotAngles / angNorm
                rel = cA - cRot
                zA = dot_product(rel, axHat)
                rVec = rel - zA * axHat
                rA = sqrt(sum(rVec**2))
                if (rA > 1.0e-10_realType) then
                    erA = rVec / rA
                    etA(1) = axHat(2) * erA(3) - axHat(3) * erA(2)
                    etA(2) = axHat(3) * erA(1) - axHat(1) * erA(3)
                    etA(3) = axHat(1) * erA(2) - axHat(2) * erA(1)
                    nDotEt = dot_product(nAB, etA)
                    cosTh = abs(nDotEt)
                    if (cosTh > 0.25_realType) useMerid = .true.
                end if
            end if
        end if

        if (useMerid) then
            do i = 1, 4
                rel = qA(:, i) - cRot
                pA2(1, i) = dot_product(rel, axHat)
                rVec = rel - pA2(1, i) * axHat
                pA2(2, i) = sqrt(sum(rVec**2))

                rel = qBt(:, i) - cRot
                pB2(1, i) = dot_product(rel, axHat)
                rVec = rel - pB2(1, i) * axHat
                pB2(2, i) = sqrt(sum(rVec**2))
            end do
            call quadOverlap2DPoints(pA2, pB2, areaMerid, cent2D)
            areaOv = areaMerid / cosTh
            sAB = areaOv * nAB
            dz = cent2D(1) - zA
            dr = cent2D(2) - rA
            dth = -(dz * dot_product(nAB, axHat) + dr * dot_product(nAB, erA)) / &
                  sign(max(cosTh, 0.25_realType), nDotEt)
            xAB = cA + dz * axHat + dr * erA + dth * etA + half * dot_product(cBt - cA, nAB) * nAB
        else
            call buildTangentBasis(qA, nAB, e1, e2)
            call quadOverlapAreaAndCentroid2D(qA, qBt, cA, e1, e2, areaOv, cent2D)
            sAB = areaOv * nAB
            xAB = cA + cent2D(1) * e1 + cent2D(2) * e2 + half * dot_product(cBt - cA, nAB) * nAB
        end if

        if (.not. flipped) then
            facS = sAB
            facX = xAB
        else
            Rab = transpose(Rba)
            facS = -matmul(Rab, sAB)
            if (facPer) then
                facX = cRot + tVec + matmul(Rab, xAB - cRot)
            else
                facX = xAB
            end if
        end if

    end subroutine evalCanonical2DFacetGeom

    subroutine updateGGIGeometry(level)
        !
        ! Smoothly update GGI facetS, facetX, recvFaceCenter, recvResidualS, and
        ! stencilWeight from current flowDoms%x and si/sj/sk for fixed facet topology.
        !
        use communication, only: adflow_comm_world, myID, nProc
        use ggiCommData, only: ggiLevels, ggiInitialized
        implicit none

        integer(kind=intType), intent(in) :: level

        integer, parameter :: nGeom = 15
        integer :: ierr, nReq, p
        integer, allocatable :: reqs(:), statuses(:, :)
        integer(kind=intType) :: u, f, m, s, off, slot, i1, i2, j1, nFac
        real(kind=realType), allocatable :: sendBuf(:), recvBuf(:), areaLoc(:)
        real(kind=realType) :: qR(3, 4), sR(3), qD(3, 4), sD(3)
        real(kind=realType) :: facS(3), facX(3), areaOv, sumFacS(3), sumFacA

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return

        allocate (sendBuf(max(1_intType, nGeom * ggiLevels(level)%nSendSlots)), &
                  recvBuf(max(1_intType, nGeom * ggiLevels(level)%nRecvSlots)), &
                  reqs(2 * nProc), statuses(MPI_STATUS_SIZE, 2 * nProc))

        ! 1. Pack sender face quad (12 reals) + outward sOut (3 reals)
        do u = 1, ggiLevels(level)%nSendSlots
            call extractFaceQuadAndSout(ggiLevels(level)%sendBlock(u), level, 1_intType, &
                                        ggiLevels(level)%sendFaceID(u), &
                                        ggiLevels(level)%sendFaceIdx(:, u), qD, sD)
            off = nGeom * (u - 1)
            sendBuf(off + 1:off + 12) = reshape(qD, (/12/))
            sendBuf(off + 13:off + 15) = sD
        end do

        ! 2. Non-blocking MPI exchange
        nReq = 0
        do p = 0, nProc - 1
            if (p == myID) cycle
            if (ggiLevels(level)%recvCounts(p) > 0) then
                nReq = nReq + 1
                call mpi_irecv(recvBuf(nGeom * ggiLevels(level)%recvDispls(p) + 1), &
                               int(nGeom * ggiLevels(level)%recvCounts(p)), adflow_real, &
                               p, 7300 + level, ADflow_comm_world, reqs(nReq), ierr)
            end if
        end do
        do p = 0, nProc - 1
            if (p == myID) cycle
            if (ggiLevels(level)%sendCounts(p) > 0) then
                nReq = nReq + 1
                call mpi_isend(sendBuf(nGeom * ggiLevels(level)%sendDispls(p) + 1), &
                               int(nGeom * ggiLevels(level)%sendCounts(p)), adflow_real, &
                               p, 7300 + level, ADflow_comm_world, reqs(nReq), ierr)
            end if
        end do
        if (ggiLevels(level)%sendCounts(myID) > 0) then
            i1 = nGeom * ggiLevels(level)%sendDispls(myID)
            i2 = nGeom * ggiLevels(level)%recvDispls(myID)
            j1 = nGeom * ggiLevels(level)%sendCounts(myID)
            recvBuf(i2 + 1:i2 + j1) = sendBuf(i1 + 1:i1 + j1)
        end if
        if (nReq > 0) then
            call mpi_waitall(nReq, reqs(1:nReq), statuses(:, 1:nReq), ierr)
        end if

        ! 3. Update local receiver face centers, facetS/facetX, recvResidualS, stencilWeight
        do f = 1, ggiLevels(level)%nRecvFaces
            call extractFaceQuadAndSout(ggiLevels(level)%recvBlock(f), level, 1_intType, &
                                        ggiLevels(level)%recvFaceID(f), &
                                        ggiLevels(level)%recvFaceIdx(:, f), qR, sR)
            ggiLevels(level)%recvFaceCenter(:, f) = fourth * (qR(:, 1) + qR(:, 2) + qR(:, 3) + qR(:, 4))

            nFac = ggiLevels(level)%facetEnd(f) - ggiLevels(level)%facetStart(f) + 1
            sumFacS = zero
            sumFacA = zero
            if (nFac > 0) then
                allocate (areaLoc(nFac))
                do m = ggiLevels(level)%facetStart(f), ggiLevels(level)%facetEnd(f)
                    slot = ggiLevels(level)%facetRecvSlot(m)
                    off = nGeom * (slot - 1)
                    qD = reshape(recvBuf(off + 1:off + 12), (/3, 4/))
                    sD = recvBuf(off + 13:off + 15)

                    call evalCanonical2DFacetGeom(qR, sR, qD, sD, &
                                                  ggiLevels(level)%facetFlipped(m), &
                                                  ggiLevels(level)%facetPeriodic(m), &
                                                  ggiLevels(level)%facetRotAngles(:, m), &
                                                  ggiLevels(level)%facetRotCenter(:, m), &
                                                  ggiLevels(level)%facetTransVec(:, m), &
                                                  facS, facX, areaOv)
                    ggiLevels(level)%facetS(:, m) = facS
                    ggiLevels(level)%facetX(:, m) = facX
                    sumFacS = sumFacS + facS
                    sumFacA = sumFacA + areaOv
                    areaLoc(m - ggiLevels(level)%facetStart(f) + 1) = areaOv
                end do
                if (ggiLevels(level)%recvHasFacets(f) .and. sumFacA > 1.0e-30_realType) then
                    do m = 1, nFac
                        s = ggiLevels(level)%stencilStart(f) + m - 1
                        ggiLevels(level)%stencilWeight(s) = areaLoc(m) / sumFacA
                    end do
                end if
                deallocate (areaLoc)
            end if
            ggiLevels(level)%recvResidualS(:, f) = sR - sumFacS
        end do

        deallocate (sendBuf, recvBuf, reqs, statuses)

    end subroutine updateGGIGeometry

    subroutine computeCanonical2DFacet(gf, df, allInt, allXYZ, allSout, &
                                       hasFac, facS, facX, facRot, facShift, facPer, areaOv, &
                                       facFlip, facAng, facCen, facTrn)
        !
        ! Strictly canonical 2D polygon-clipped supermesh facet between global faces
        ! gf and df. Always orders (a, b) = (min(gf,df), max(gf,df)) and computes
        ! geometry in a's frame using a's exact CGNS transform, then maps back to gf.
        ! Guarantees bitwise reciprocity: A_ab == A_ba and S_ba == -R_ab * S_ab!
        !
        use cgnsGrid, only: cgnsDoms, cgnsNonMatchAbuttingConnType
        implicit none

        integer(kind=intType), intent(in) :: gf, df, allInt(:, :)
        real(kind=realType), intent(in) :: allXYZ(:, :), allSout(:, :)
        logical, intent(out) :: hasFac, facPer, facFlip
        real(kind=realType), intent(out) :: facS(3), facX(3), facRot(3, 3), facShift(3), areaOv
        real(kind=realType), intent(out) :: facAng(3), facCen(3), facTrn(3)

        integer(kind=intType) :: ga, gb, i
        logical :: flipped
        type(cgnsNonMatchAbuttingConnType), pointer :: connA
        real(kind=realType) :: qA(3, 4), qB(3, 4), qBt(3, 4), sA(3), sB(3), sBt(3)
        real(kind=realType) :: qR(3, 4), qD(3, 4), sR(3), sD(3)
        real(kind=realType) :: areaA, areaB, nA(3), nBt(3), nAB(3), normN, cA(3), cBt(3)
        real(kind=realType) :: aMin(3), aMax(3), bMin(3), bMax(3), La, Lb, tol
        real(kind=realType) :: effDistN
        real(kind=realType) :: Rba(3, 3), Rab(3, 3), cRot(3), tVec(3), rotAngles(3)

        hasFac = .false.
        facS = zero; facX = zero; facShift = zero; areaOv = zero
        facRot = zero; facRot(1, 1) = one; facRot(2, 2) = one; facRot(3, 3) = one
        facPer = .false.; facFlip = .false.
        facAng = zero; facCen = zero; facTrn = zero

        if (.not. (isDeclaredDonor(gf, df, allInt) .and. isDeclaredDonor(df, gf, allInt))) return

        if (gf < df) then
            ga = gf; gb = df; flipped = .false.
        else
            ga = df; gb = gf; flipped = .true.
        end if

        connA => cgnsDoms(allInt(3, ga))%connNonMatchAbutting(allInt(5, ga))
        facPer = connA%periodic
        facFlip = flipped

        qA = reshape(allXYZ(:, ga), (/3, 4/))
        qB = reshape(allXYZ(:, gb), (/3, 4/))
        sA = allSout(:, ga)
        sB = allSout(:, gb)

        if (facPer) then
            rotAngles = connA%rotationAngles
            call buildInverseRotMatrix(rotAngles, Rba)
            cRot = connA%rotationCenter
            tVec = connA%translation
            do i = 1, 4
                qBt(:, i) = cRot + matmul(Rba, qB(:, i) - cRot - tVec)
            end do
            sBt = matmul(Rba, sB)
        else
            rotAngles = zero
            Rba = zero; Rba(1, 1) = one; Rba(2, 2) = one; Rba(3, 3) = one
            cRot = zero; tVec = zero
            qBt = qB
            sBt = sB
        end if
        facAng = rotAngles; facCen = cRot; facTrn = tVec

        areaA = sqrt(sum(sA**2))
        areaB = sqrt(sum(sBt**2))
        if (areaA <= 1.0e-30_realType .or. areaB <= 1.0e-30_realType) return

        ! Symmetric 3D AABB reject
        La = maxQuadEdge(qA)
        Lb = maxQuadEdge(qBt)
        tol = max(0.5_realType * max(La, Lb), 1.0e-3_realType)
        aMin = minval(qA, dim=2); aMax = maxval(qA, dim=2)
        bMin = minval(qBt, dim=2); bMax = maxval(qBt, dim=2)
        if (bMax(1) < aMin(1) - tol .or. bMin(1) > aMax(1) + tol) return
        if (bMax(2) < aMin(2) - tol .or. bMin(2) > aMax(2) + tol) return
        if (bMax(3) < aMin(3) - tol .or. bMin(3) > aMax(3) + tol) return

        ! Opposing outward normal alignment check
        nA = sA / areaA
        nBt = sBt / areaB
        if (dot_product(nA, nBt) > -0.5_realType) return

        ! Shared canonical outward normal pointing from a -> b
        nAB = nA - nBt
        normN = sqrt(sum(nAB**2))
        if (normN <= 1.0e-20_realType) return
        nAB = nAB / normN

        cA = fourth * (qA(:, 1) + qA(:, 2) + qA(:, 3) + qA(:, 4))
        cBt = fourth * (qBt(:, 1) + qBt(:, 2) + qBt(:, 3) + qBt(:, 4))

        ! Symmetric normal distance check (minimum over vertices and centroids)
        effDistN = min(abs(dot_product(cBt - cA, nAB)), &
                       abs(dot_product(qBt(:, 1) - cA, nAB)), abs(dot_product(qBt(:, 2) - cA, nAB)), &
                       abs(dot_product(qBt(:, 3) - cA, nAB)), abs(dot_product(qBt(:, 4) - cA, nAB)), &
                       abs(dot_product(qA(:, 1) - cBt, nAB)), abs(dot_product(qA(:, 2) - cBt, nAB)), &
                       abs(dot_product(qA(:, 3) - cBt, nAB)), abs(dot_product(qA(:, 4) - cBt, nAB)))
        if (effDistN > tol) return

        qR = reshape(allXYZ(:, gf), (/3, 4/))
        sR = allSout(:, gf)
        qD = reshape(allXYZ(:, df), (/3, 4/))
        sD = allSout(:, df)

        call evalCanonical2DFacetGeom(qR, sR, qD, sD, flipped, facPer, rotAngles, cRot, tVec, &
                                      facS, facX, areaOv)
        if (areaOv <= 1.0e-12_realType * min(areaA, areaB)) then
            facS = zero; facX = zero; areaOv = zero
            return
        end if

        hasFac = .true.
        if (.not. flipped) then
            facRot = Rba
            if (facPer) then
                facShift = cRot - matmul(Rba, cRot + tVec)
            else
                facShift = zero
            end if
        else
            Rab = transpose(Rba)
            if (facPer) then
                facShift = cRot + tVec - matmul(Rab, cRot)
            else
                facShift = zero
            end if
            facRot = Rab
        end if

    end subroutine computeCanonical2DFacet

    subroutine quadSliceU2AtU1(q, origin, e1, e2, u1q, u2Lo, u2Hi, valid)
        !
        ! Intersect the 4 edges of quad q (projected to 2D (u1, u2) relative to origin)
        ! with vertical line u1 = u1q, returning the exact local e2 interval [u2Lo, u2Hi]
        ! free of quad slope/curvature bounding-box inflation.
        !
        implicit none
        real(kind=realType), intent(in) :: q(3, 4), origin(3), e1(3), e2(3), u1q
        real(kind=realType), intent(out) :: u2Lo, u2Hi
        logical, intent(out) :: valid

        real(kind=realType) :: u1(4), u2(4), rel(3), a1, b1, t, v2
        integer(kind=intType) :: i, nxt

        do i = 1, 4
            rel = q(:, i) - origin
            u1(i) = dot_product(rel, e1)
            u2(i) = dot_product(rel, e2)
        end do

        u2Lo = 1.0e30_realType
        u2Hi = -1.0e30_realType
        valid = .false.
        do i = 1, 4
            nxt = mod(i, 4) + 1
            a1 = u1(i); b1 = u1(nxt)
            if ((a1 <= u1q .and. b1 >= u1q) .or. (b1 <= u1q .and. a1 >= u1q)) then
                if (abs(b1 - a1) > 1.0e-15_realType) then
                    t = (u1q - a1) / (b1 - a1)
                    v2 = u2(i) + t * (u2(nxt) - u2(i))
                    u2Lo = min(u2Lo, v2); u2Hi = max(u2Hi, v2); valid = .true.
                else
                    u2Lo = min(u2Lo, u2(i), u2(nxt)); u2Hi = max(u2Hi, u2(i), u2(nxt)); valid = .true.
                end if
            end if
        end do
        if (.not. valid) then
            u2Lo = minval(u2); u2Hi = maxval(u2)
        end if
    end subroutine quadSliceU2AtU1

    real(kind=realType) function computeFaceBestGap2(gf, nGlobalFaces, allInt, allXYZ, allSout) result(bestDist2)
        !
        ! Compute minimum local e2 center-to-center distance (at exact u1 overlap midpoint)
        ! for a curved-wall thin face gf over all valid opposite-normal overlapping donors.
        ! Identical on all MPI ranks.
        !
        use cgnsGrid, only: cgnsDoms, cgnsNonMatchAbuttingConnType
        implicit none
        integer(kind=intType), intent(in) :: gf, nGlobalFaces, allInt(:, :)
        real(kind=realType), intent(in) :: allXYZ(:, :), allSout(:, :)

        integer(kind=intType) :: df, i
        type(cgnsNonMatchAbuttingConnType), pointer :: conn
        real(kind=realType) :: qR(3, 4), qD(3, 4), qDt(3, 4), sR(3), sD(3), sDt(3), cR(3), cDt(3)
        real(kind=realType) :: nR(3), nDt(3), e1(3), e2(3), L1, L2, Ld, areaR, areaD
        real(kind=realType) :: u1Rmin, u1Rmax, u1Dmin, u1Dmax, ov1D, u1Mid
        real(kind=realType) :: u2Rlo, u2Rhi, u2Dlo, u2Dhi, dist2Loc, effDistN
        real(kind=realType) :: rotMat(3, 3), cRot(3), tVec(3)
        logical :: vR, vD

        bestDist2 = 1.0e30_realType
        conn => cgnsDoms(allInt(3, gf))%connNonMatchAbutting(allInt(5, gf))
        if (conn%periodic) then
            call buildInverseRotMatrix(conn%rotationAngles, rotMat)
            cRot = conn%rotationCenter
            tVec = conn%translation
        else
            rotMat = zero; rotMat(1, 1) = one; rotMat(2, 2) = one; rotMat(3, 3) = one
            cRot = zero; tVec = zero
        end if

        qR = reshape(allXYZ(:, gf), (/3, 4/))
        sR = allSout(:, gf)
        areaR = sqrt(max(sum(sR**2), 1.0e-30_realType))
        nR = sR / areaR
        cR = fourth * (qR(:, 1) + qR(:, 2) + qR(:, 3) + qR(:, 4))
        call buildLongShortBasis(qR, nR, e1, e2, L1, L2)

        u1Rmin = minval((/dot_product(qR(:, 1) - cR, e1), dot_product(qR(:, 2) - cR, e1), &
                          dot_product(qR(:, 3) - cR, e1), dot_product(qR(:, 4) - cR, e1)/))
        u1Rmax = maxval((/dot_product(qR(:, 1) - cR, e1), dot_product(qR(:, 2) - cR, e1), &
                          dot_product(qR(:, 3) - cR, e1), dot_product(qR(:, 4) - cR, e1)/))

        do df = 1, nGlobalFaces
            if (df == gf) cycle
            if (.not. (isDeclaredDonor(gf, df, allInt) .and. isDeclaredDonor(df, gf, allInt))) cycle
            qD = reshape(allXYZ(:, df), (/3, 4/))
            sD = allSout(:, df)
            if (conn%periodic) then
                do i = 1, 4
                    qDt(:, i) = cRot + matmul(rotMat, qD(:, i) - cRot - tVec)
                end do
                sDt = matmul(rotMat, sD)
            else
                qDt = qD; sDt = sD
            end if
            areaD = sqrt(max(sum(sDt**2), 1.0e-30_realType))
            nDt = sDt / areaD
            if (dot_product(nR, nDt) > -0.5_realType) cycle

            cDt = fourth * (qDt(:, 1) + qDt(:, 2) + qDt(:, 3) + qDt(:, 4))
            Ld = maxQuadEdge(qDt)
            effDistN = min(abs(dot_product(cDt - cR, nR)), &
                           abs(dot_product(qDt(:, 1) - cR, nR)), abs(dot_product(qDt(:, 2) - cR, nR)), &
                           abs(dot_product(qDt(:, 3) - cR, nR)), abs(dot_product(qDt(:, 4) - cR, nR)))
            if (effDistN > max(0.5_realType * max(L1, L2, Ld), 1.0e-3_realType)) cycle

            u1Dmin = minval((/dot_product(qDt(:, 1) - cR, e1), dot_product(qDt(:, 2) - cR, e1), &
                              dot_product(qDt(:, 3) - cR, e1), dot_product(qDt(:, 4) - cR, e1)/))
            u1Dmax = maxval((/dot_product(qDt(:, 1) - cR, e1), dot_product(qDt(:, 2) - cR, e1), &
                              dot_product(qDt(:, 3) - cR, e1), dot_product(qDt(:, 4) - cR, e1)/))
            ov1D = min(u1Rmax, u1Dmax) - max(u1Rmin, u1Dmin)
            if (ov1D <= 1.0e-10_realType * L1) cycle

            u1Mid = half * (min(u1Rmax, u1Dmax) + max(u1Rmin, u1Dmin))
            call quadSliceU2AtU1(qR, cR, e1, e2, u1Mid, u2Rlo, u2Rhi, vR)
            call quadSliceU2AtU1(qDt, cR, e1, e2, u1Mid, u2Dlo, u2Dhi, vD)
            dist2Loc = abs(half * (u2Rlo + u2Rhi) - half * (u2Dlo + u2Dhi))
            if (dist2Loc < bestDist2) bestDist2 = dist2Loc
        end do
    end function computeFaceBestGap2

    subroutine computeCanonicalWallSnapFacet(gf, df, allInt, allXYZ, allSout, &
                                             allCov2D, allBestGap2, &
                                             hasFac, facS, facX, facRot, facShift, facPer, areaOv)
        !
        ! Strictly symmetric Pass-2 local-slice thin-wall snapping for y+~1 faces on
        ! curved hub/casing splines whose chord sag exceeds L2. Evaluates exact e2
        ! slice at u1Mid so each wall layer matches ONLY its true 1-to-1 layer partner!
        !
        use cgnsGrid, only: cgnsDoms, cgnsNonMatchAbuttingConnType
        implicit none

        integer(kind=intType), intent(in) :: gf, df, allInt(:, :)
        real(kind=realType), intent(in) :: allXYZ(:, :), allSout(:, :), allCov2D(:), allBestGap2(:)
        logical, intent(out) :: hasFac, facPer
        real(kind=realType), intent(out) :: facS(3), facX(3), facRot(3, 3), facShift(3), areaOv

        integer(kind=intType) :: ga, gb, i
        logical :: flipped, vA, vB
        type(cgnsNonMatchAbuttingConnType), pointer :: connA
        real(kind=realType) :: qA(3, 4), qB(3, 4), qBt(3, 4), sA(3), sB(3), sBt(3)
        real(kind=realType) :: areaA, areaB, nA(3), nBt(3), nAB(3), normN, cA(3), cBt(3)
        real(kind=realType) :: e1(3), e2(3), L1, L2, La, Lb, tol, effDistN
        real(kind=realType) :: u1Amin, u1Amax, u1Bmin, u1Bmax
        real(kind=realType) :: u2Alo, u2Ahi, u2Blo, u2Bhi, hA, dist2Loc, ov1D, u1Mid, xAB(3), sAB(3)
        real(kind=realType) :: Rba(3, 3), Rab(3, 3), cRot(3), tVec(3)

        hasFac = .false.
        facS = zero; facX = zero; facShift = zero; areaOv = zero
        facRot = zero; facRot(1, 1) = one; facRot(2, 2) = one; facRot(3, 3) = one
        facPer = .false.

        if (.not. (isDeclaredDonor(gf, df, allInt) .and. isDeclaredDonor(df, gf, allInt))) return

        ! Choose the thin uncovered face as canonical frame 'ga' (tie-break by min index)
        if (allCov2D(gf) < 0.50_realType .and. allCov2D(df) >= 0.50_realType) then
            ga = gf; gb = df; flipped = .false.
        else if (allCov2D(df) < 0.50_realType .and. allCov2D(gf) >= 0.50_realType) then
            ga = df; gb = gf; flipped = .true.
        else if (gf < df) then
            ga = gf; gb = df; flipped = .false.
        else
            ga = df; gb = gf; flipped = .true.
        end if

        connA => cgnsDoms(allInt(3, ga))%connNonMatchAbutting(allInt(5, ga))
        facPer = connA%periodic

        qA = reshape(allXYZ(:, ga), (/3, 4/))
        qB = reshape(allXYZ(:, gb), (/3, 4/))
        sA = allSout(:, ga)
        sB = allSout(:, gb)

        if (facPer) then
            call buildInverseRotMatrix(connA%rotationAngles, Rba)
            cRot = connA%rotationCenter
            tVec = connA%translation
            do i = 1, 4
                qBt(:, i) = cRot + matmul(Rba, qB(:, i) - cRot - tVec)
            end do
            sBt = matmul(Rba, sB)
        else
            Rba = zero; Rba(1, 1) = one; Rba(2, 2) = one; Rba(3, 3) = one
            cRot = zero; tVec = zero
            qBt = qB; sBt = sB
        end if

        areaA = sqrt(sum(sA**2))
        areaB = sqrt(sum(sBt**2))
        if (areaA <= 1.0e-30_realType .or. areaB <= 1.0e-30_realType) return
        nA = sA / areaA
        nBt = sBt / areaB
        if (dot_product(nA, nBt) > -0.5_realType) return

        nAB = nA - nBt
        normN = sqrt(sum(nAB**2))
        if (normN <= 1.0e-20_realType) return
        nAB = nAB / normN

        cA = fourth * (qA(:, 1) + qA(:, 2) + qA(:, 3) + qA(:, 4))
        cBt = fourth * (qBt(:, 1) + qBt(:, 2) + qBt(:, 3) + qBt(:, 4))
        La = maxQuadEdge(qA)
        Lb = maxQuadEdge(qBt)
        tol = max(0.5_realType * max(La, Lb), 1.0e-3_realType)
        effDistN = min(abs(dot_product(cBt - cA, nA)), &
                       abs(dot_product(qBt(:, 1) - cA, nA)), abs(dot_product(qBt(:, 2) - cA, nA)), &
                       abs(dot_product(qBt(:, 3) - cA, nA)), abs(dot_product(qBt(:, 4) - cA, nA)))
        if (effDistN > tol) return

        call buildLongShortBasis(qA, nA, e1, e2, L1, L2)

        u1Amin = minval((/dot_product(qA(:, 1) - cA, e1), dot_product(qA(:, 2) - cA, e1), &
                          dot_product(qA(:, 3) - cA, e1), dot_product(qA(:, 4) - cA, e1)/))
        u1Amax = maxval((/dot_product(qA(:, 1) - cA, e1), dot_product(qA(:, 2) - cA, e1), &
                          dot_product(qA(:, 3) - cA, e1), dot_product(qA(:, 4) - cA, e1)/))
        u1Bmin = minval((/dot_product(qBt(:, 1) - cA, e1), dot_product(qBt(:, 2) - cA, e1), &
                          dot_product(qBt(:, 3) - cA, e1), dot_product(qBt(:, 4) - cA, e1)/))
        u1Bmax = maxval((/dot_product(qBt(:, 1) - cA, e1), dot_product(qBt(:, 2) - cA, e1), &
                          dot_product(qBt(:, 3) - cA, e1), dot_product(qBt(:, 4) - cA, e1)/))

        ov1D = min(u1Amax, u1Bmax) - max(u1Amin, u1Bmin)
        if (ov1D <= 1.0e-10_realType * L1) return

        u1Mid = half * (min(u1Amax, u1Bmax) + max(u1Amin, u1Bmin))
        call quadSliceU2AtU1(qA, cA, e1, e2, u1Mid, u2Alo, u2Ahi, vA)
        call quadSliceU2AtU1(qBt, cA, e1, e2, u1Mid, u2Blo, u2Bhi, vB)
        hA = max(u2Ahi - u2Alo, 1.0e-8_realType)
        dist2Loc = abs(half * (u2Alo + u2Ahi) - half * (u2Blo + u2Bhi))
        if (dist2Loc > allBestGap2(ga) + 0.30_realType * hA + 1.0e-7_realType) return

        hasFac = .true.
        areaOv = areaA * min(one, ov1D / max(u1Amax - u1Amin, 1.0e-20_realType))
        sAB = areaOv * nAB
        xAB = cA + u1Mid * e1 + half * (u2Alo + u2Ahi) * e2 + half * dot_product(cBt - cA, nAB) * nAB

        if (.not. flipped) then
            facS = sAB
            facX = xAB
            facRot = Rba
            if (facPer) then
                facShift = cRot - matmul(Rba, cRot + tVec)
            else
                facShift = zero
            end if
        else
            Rab = transpose(Rba)
            facS = -matmul(Rab, sAB)
            if (facPer) then
                facX = cRot + tVec + matmul(Rab, xAB - cRot)
                facShift = cRot + tVec - matmul(Rab, cRot)
            else
                facX = xAB
                facShift = zero
            end if
            facRot = Rab
        end if

    end subroutine computeCanonicalWallSnapFacet

    ! =========================================================================
    ! Low-level geometric & array utilities
    ! =========================================================================

    real(kind=realType) function maxQuadEdge(q) result(Lm)
        implicit none
        real(kind=realType), intent(in) :: q(3, 4)
        Lm = max(sqrt(sum((q(:, 2) - q(:, 1))**2)), sqrt(sum((q(:, 4) - q(:, 1))**2)), &
                 sqrt(sum((q(:, 3) - q(:, 2))**2)), sqrt(sum((q(:, 3) - q(:, 4))**2)), 1.0e-12_realType)
    end function maxQuadEdge

    subroutine buildInverseRotMatrix(angles, rotMat)
        implicit none
        real(kind=realType), intent(in) :: angles(3)
        real(kind=realType), intent(out) :: rotMat(3, 3)

        real(kind=realType) :: ct, st, cp, sp, cs, ss

        ct = cos(angles(1)); st = sin(angles(1))
        cp = cos(angles(2)); sp = sin(angles(2))
        cs = cos(angles(3)); ss = sin(angles(3))

        rotMat(1, 1) = cp * cs
        rotMat(1, 2) = cp * ss
        rotMat(1, 3) = -sp

        rotMat(2, 1) = st * sp * cs - ct * ss
        rotMat(2, 2) = st * sp * ss + ct * cs
        rotMat(2, 3) = st * cp

        rotMat(3, 1) = ct * sp * cs + st * ss
        rotMat(3, 2) = ct * sp * ss - st * cs
        rotMat(3, 3) = ct * cp
    end subroutine buildInverseRotMatrix

    subroutine buildTangentBasis(q, nVec, e1, e2)
        implicit none
        real(kind=realType), intent(in) :: q(3, 4), nVec(3)
        real(kind=realType), intent(out) :: e1(3), e2(3)
        real(kind=realType) :: v1(3), v2(3), n1, n2

        v1 = q(:, 2) - q(:, 1); v1 = v1 - dot_product(v1, nVec) * nVec; n1 = sqrt(sum(v1**2))
        v2 = q(:, 4) - q(:, 1); v2 = v2 - dot_product(v2, nVec) * nVec; n2 = sqrt(sum(v2**2))
        if (n1 >= n2 .and. n1 > 1.0e-30_realType) then
            e1 = v1 / n1
        else if (n2 > 1.0e-30_realType) then
            e1 = v2 / n2
        else
            if (abs(nVec(1)) < 0.9_realType) then
                e1 = (/one, zero, zero/) - nVec(1) * nVec
            else
                e1 = (/zero, one, zero/) - nVec(2) * nVec
            end if
            e1 = e1 / sqrt(max(sum(e1**2), 1.0e-30_realType))
        end if
        e2(1) = nVec(2) * e1(3) - nVec(3) * e1(2)
        e2(2) = nVec(3) * e1(1) - nVec(1) * e1(3)
        e2(3) = nVec(1) * e1(2) - nVec(2) * e1(1)
    end subroutine buildTangentBasis

    subroutine buildLongShortBasis(q, nVec, e1, e2, L1, L2)
        implicit none
        real(kind=realType), intent(in) :: q(3, 4), nVec(3)
        real(kind=realType), intent(out) :: e1(3), e2(3), L1, L2
        real(kind=realType) :: tmpV(3), tmpS

        call buildTangentBasis(q, nVec, e1, e2)
        L1 = max(abs(dot_product(q(:, 2) - q(:, 1), e1)), abs(dot_product(q(:, 3) - q(:, 4), e1)), 1.0e-12_realType)
        L2 = max(abs(dot_product(q(:, 4) - q(:, 1), e2)), abs(dot_product(q(:, 3) - q(:, 2), e2)), 1.0e-12_realType)
        if (L2 > L1) then
            tmpV = e1; e1 = e2; e2 = -tmpV
            tmpS = L1; L1 = L2; L2 = tmpS
        end if
    end subroutine buildLongShortBasis

    subroutine buildQuadBasis(q, nVec, e1, e2, area)
        implicit none
        real(kind=realType), intent(in) :: q(3, 4)
        real(kind=realType), intent(out) :: nVec(3), e1(3), e2(3), area

        real(kind=realType) :: d1(3), d2(3), cr(3), normC

        d1 = q(:, 3) - q(:, 1)
        d2 = q(:, 4) - q(:, 2)
        cr(1) = d1(2) * d2(3) - d1(3) * d2(2)
        cr(2) = d1(3) * d2(1) - d1(1) * d2(3)
        cr(3) = d1(1) * d2(2) - d1(2) * d2(1)
        normC = sqrt(sum(cr**2))
        area = half * normC
        if (normC > 1.0e-30_realType) then
            nVec = cr / normC
        else
            nVec = (/one, zero, zero/)
        end if
        call buildTangentBasis(q, nVec, e1, e2)
    end subroutine buildQuadBasis

    subroutine quadOverlap2DPoints(pR, pD, totalArea, cent2D)
        implicit none
        real(kind=realType), intent(in) :: pR(2, 4), pD(2, 4)
        real(kind=realType), intent(out) :: totalArea, cent2D(2)

        real(kind=realType) :: tR(2, 3), tD(2, 3), aTri, cTri(2)
        integer(kind=intType) :: itR, itD
        integer(kind=intType), parameter :: triIdx(3, 2) = reshape((/1, 2, 3, 1, 3, 4/), (/3, 2/))

        totalArea = zero
        cent2D = zero
        do itR = 1, 2
            tR(:, 1) = pR(:, triIdx(1, itR))
            tR(:, 2) = pR(:, triIdx(2, itR))
            tR(:, 3) = pR(:, triIdx(3, itR))
            call ensureCCW2D(tR)
            do itD = 1, 2
                tD(:, 1) = pD(:, triIdx(1, itD))
                tD(:, 2) = pD(:, triIdx(2, itD))
                tD(:, 3) = pD(:, triIdx(3, itD))
                call ensureCCW2D(tD)
                call clipTriangleAreaAndCentroid2D(tR, tD, aTri, cTri)
                if (aTri > zero) then
                    totalArea = totalArea + aTri
                    cent2D = cent2D + aTri * cTri
                end if
            end do
        end do
        if (totalArea > 1.0e-30_realType) then
            cent2D = cent2D / totalArea
        else
            cent2D = zero
        end if
    end subroutine quadOverlap2DPoints

    subroutine quadOverlapAreaAndCentroid2D(qR, qD, origin, e1, e2, totalArea, cent2D)
        implicit none
        real(kind=realType), intent(in) :: qR(3, 4), qD(3, 4), origin(3), e1(3), e2(3)
        real(kind=realType), intent(out) :: totalArea, cent2D(2)

        real(kind=realType) :: pR(2, 4), pD(2, 4), tR(2, 3), tD(2, 3), rel(3), aTri, cTri(2)
        integer(kind=intType) :: i, itR, itD
        integer(kind=intType), parameter :: triIdx(3, 2) = reshape((/1, 2, 3, 1, 3, 4/), (/3, 2/))

        do i = 1, 4
            rel = qR(:, i) - origin
            pR(1, i) = dot_product(rel, e1)
            pR(2, i) = dot_product(rel, e2)
            rel = qD(:, i) - origin
            pD(1, i) = dot_product(rel, e1)
            pD(2, i) = dot_product(rel, e2)
        end do

        totalArea = zero
        cent2D = zero
        do itR = 1, 2
            tR(:, 1) = pR(:, triIdx(1, itR))
            tR(:, 2) = pR(:, triIdx(2, itR))
            tR(:, 3) = pR(:, triIdx(3, itR))
            call ensureCCW2D(tR)
            do itD = 1, 2
                tD(:, 1) = pD(:, triIdx(1, itD))
                tD(:, 2) = pD(:, triIdx(2, itD))
                tD(:, 3) = pD(:, triIdx(3, itD))
                call ensureCCW2D(tD)
                call clipTriangleAreaAndCentroid2D(tR, tD, aTri, cTri)
                if (aTri > zero) then
                    totalArea = totalArea + aTri
                    cent2D = cent2D + aTri * cTri
                end if
            end do
        end do
        if (totalArea > 1.0e-30_realType) then
            cent2D = cent2D / totalArea
        else
            cent2D = zero
        end if
    end subroutine quadOverlapAreaAndCentroid2D

    subroutine ensureCCW2D(tri)
        implicit none
        real(kind=realType), intent(inout) :: tri(2, 3)
        real(kind=realType) :: cross, tmp(2)
        cross = (tri(1, 2) - tri(1, 1)) * (tri(2, 3) - tri(2, 1)) - &
                (tri(2, 2) - tri(2, 1)) * (tri(1, 3) - tri(1, 1))
        if (cross < zero) then
            tmp = tri(:, 2)
            tri(:, 2) = tri(:, 3)
            tri(:, 3) = tmp
        end if
    end subroutine ensureCCW2D

    subroutine clipTriangleAreaAndCentroid2D(clipTri, subjTri, area, cent)
        ! Sutherland-Hodgman clipping of CCW subject triangle against CCW clip triangle.
        implicit none
        real(kind=realType), intent(in) :: clipTri(2, 3), subjTri(2, 3)
        real(kind=realType), intent(out) :: area, cent(2)

        real(kind=realType) :: poly(2, 12), outPoly(2, 12)
        real(kind=realType) :: ax, ay, bx, by, ex, ey, s1, s2, t, p1(2), p2(2), cr, sig2, cx, cy
        integer(kind=intType) :: nPoly, nOut, e, i, nxt

        nPoly = 3
        poly(:, 1:3) = subjTri(:, 1:3)

        do e = 1, 3
            if (nPoly == 0) exit
            ax = clipTri(1, e); ay = clipTri(2, e)
            nxt = mod(e, 3) + 1
            bx = clipTri(1, nxt); by = clipTri(2, nxt)
            ex = bx - ax; ey = by - ay

            nOut = 0
            do i = 1, nPoly
                p1 = poly(:, i)
                p2 = poly(:, mod(i, nPoly) + 1)
                s1 = ex * (p1(2) - ay) - ey * (p1(1) - ax)
                s2 = ex * (p2(2) - ay) - ey * (p2(1) - ax)

                if (s1 >= zero) then
                    nOut = nOut + 1
                    outPoly(:, nOut) = p1
                    if (s2 < zero) then
                        t = s1 / (s1 - s2)
                        nOut = nOut + 1
                        outPoly(:, nOut) = p1 + t * (p2 - p1)
                    end if
                else if (s2 >= zero) then
                    t = s1 / (s1 - s2)
                    nOut = nOut + 1
                    outPoly(:, nOut) = p1 + t * (p2 - p1)
                end if
            end do
            nPoly = nOut
            if (nPoly > 0) poly(:, 1:nPoly) = outPoly(:, 1:nPoly)
        end do

        area = zero
        cent = zero
        if (nPoly >= 3) then
            sig2 = zero; cx = zero; cy = zero
            do i = 1, nPoly
                nxt = mod(i, nPoly) + 1
                cr = poly(1, i) * poly(2, nxt) - poly(2, i) * poly(1, nxt)
                sig2 = sig2 + cr
                cx = cx + (poly(1, i) + poly(1, nxt)) * cr
                cy = cy + (poly(2, i) + poly(2, nxt)) * cr
            end do
            area = half * abs(sig2)
            if (abs(sig2) > 1.0e-30_realType) then
                cent(1) = cx / (three * sig2)
                cent(2) = cy / (three * sig2)
            end if
        end if
    end subroutine clipTriangleAreaAndCentroid2D

    subroutine growIntArr(arr, nOld, nNew)
        implicit none
        integer(kind=intType), allocatable, intent(inout) :: arr(:)
        integer(kind=intType), intent(in) :: nOld, nNew
        integer(kind=intType), allocatable :: tmp(:)
        allocate (tmp(nNew))
        tmp(1:nOld) = arr(1:nOld)
        call move_alloc(tmp, arr)
    end subroutine growIntArr

    subroutine growLogArr(arr, nOld, nNew)
        implicit none
        logical, allocatable, intent(inout) :: arr(:)
        integer(kind=intType), intent(in) :: nOld, nNew
        logical, allocatable :: tmp(:)
        allocate (tmp(nNew))
        tmp(1:nOld) = arr(1:nOld)
        call move_alloc(tmp, arr)
    end subroutine growLogArr

    subroutine growRealArr(arr, nOld, nNew)
        implicit none
        real(kind=realType), allocatable, intent(inout) :: arr(:)
        integer(kind=intType), intent(in) :: nOld, nNew
        real(kind=realType), allocatable :: tmp(:)
        allocate (tmp(nNew))
        tmp(1:nOld) = arr(1:nOld)
        call move_alloc(tmp, arr)
    end subroutine growRealArr

    subroutine growReal2D(arr, d1, nOld, nNew)
        implicit none
        real(kind=realType), allocatable, intent(inout) :: arr(:, :)
        integer(kind=intType), intent(in) :: d1, nOld, nNew
        real(kind=realType), allocatable :: tmp(:, :)
        allocate (tmp(d1, nNew))
        tmp(:, 1:nOld) = arr(:, 1:nOld)
        call move_alloc(tmp, arr)
    end subroutine growReal2D

    subroutine growReal3D(arr, d1, d2, nOld, nNew)
        implicit none
        real(kind=realType), allocatable, intent(inout) :: arr(:, :, :)
        integer(kind=intType), intent(in) :: d1, d2, nOld, nNew
        real(kind=realType), allocatable :: tmp(:, :, :)
        allocate (tmp(d1, d2, nNew))
        tmp(:, :, 1:nOld) = arr(:, :, 1:nOld)
        call move_alloc(tmp, arr)
    end subroutine growReal3D

end module ggiInterface
