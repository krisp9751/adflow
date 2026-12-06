module turboBC
    !
    ! Turbomachinery boundary conditions for steady multi-row stage simulations in ADflow:
    !   - Radial inlet profile (Pt, Tt, alpha, phi, nuTilde vs radius, SI units)
    !   - Radial equilibrium static pressure outflow (midspan p_mid anchor)
    !   - Constant-area mixed-out inter-row mixing planes (exact 1D flux conservation
    !     with low-Mach / reverse-flow safe fallback, matching SU2 MIXEDOUT)
    !   - Exact spanwise plane profile extraction for post-processing & monitoring
    !
    use constants
    implicit none
    save

contains

    ! =========================================================================
    ! Public API (called from Python via f2py)
    ! =========================================================================

    subroutine clearAllTurboBCs()
        use turboBCData, only: clearTurboBCs
        implicit none
        call clearTurboBCs()
    end subroutine clearAllTurboBCs

    subroutine setTurboBCUpdateParams(updateFreq, freezeUpdates)
        use turboBCData, only: turboBCUpdateFreq, turboBCFreezeUpdates
        implicit none
        integer(kind=intType), intent(in) :: updateFreq
        logical, intent(in) :: freezeUpdates
        turboBCUpdateFreq = max(1_intType, updateFreq)
        turboBCFreezeUpdates = freezeUpdates
    end subroutine setTurboBCUpdateParams

    subroutine setRadialInletProfile(famNameIn, nPts, rTab, ptTab, ttTab, &
                                     alphaDegTab, phiDegTab, nuTildeTab, &
                                     axisIn, originIn)
        !
        ! Register (or replace) a radial total-condition + angle + SA nuTilde inlet profile
        ! on CGNS surface family famNameIn (all inputs in SI units, angles in degrees).
        !
        use turboBCData
        use communication, only: myID
        use utils, only: convertToLowerCase, terminate
        implicit none

        character(len=*), intent(in) :: famNameIn
        integer(kind=intType), intent(in) :: nPts
        real(kind=realType), intent(in) :: rTab(nPts), ptTab(nPts), ttTab(nPts)
        real(kind=realType), intent(in) :: alphaDegTab(nPts), phiDegTab(nPts), nuTildeTab(nPts)
        real(kind=realType), intent(in) :: axisIn(3), originIn(3)

        character(len=maxCGNSNameLen) :: famLower
        integer(kind=intType) :: idx, i, fid
        real(kind=realType) :: anorm

        if (nPts < 1) call terminate("setRadialInletProfile", "nPts must be >= 1")

        famLower = adjustl(famNameIn)
        call convertToLowerCase(famLower)
        fid = findFamilyID(famLower)
        if (fid == 0) then
            call terminate("setRadialInletProfile", "Unknown surface family: "//trim(famLower))
        end if

        ! Reuse existing slot if same family, else append
        idx = 0
        do i = 1, nRadialInlets
            if (radialInlets(i)%active .and. radialInlets(i)%famID == fid) then
                idx = i
                exit
            end if
        end do
        if (idx == 0) then
            nRadialInlets = nRadialInlets + 1
            if (nRadialInlets > maxRadialInlets) then
                call terminate("setRadialInletProfile", "Exceeded maxRadialInlets")
            end if
            idx = nRadialInlets
        end if

        if (allocated(radialInlets(idx)%rTab)) deallocate (radialInlets(idx)%rTab)
        if (allocated(radialInlets(idx)%ptTab)) deallocate (radialInlets(idx)%ptTab)
        if (allocated(radialInlets(idx)%ttTab)) deallocate (radialInlets(idx)%ttTab)
        if (allocated(radialInlets(idx)%alphaRadTab)) deallocate (radialInlets(idx)%alphaRadTab)
        if (allocated(radialInlets(idx)%phiRadTab)) deallocate (radialInlets(idx)%phiRadTab)
        if (allocated(radialInlets(idx)%nuTildeTab)) deallocate (radialInlets(idx)%nuTildeTab)

        allocate (radialInlets(idx)%rTab(nPts), &
                  radialInlets(idx)%ptTab(nPts), &
                  radialInlets(idx)%ttTab(nPts), &
                  radialInlets(idx)%alphaRadTab(nPts), &
                  radialInlets(idx)%phiRadTab(nPts), &
                  radialInlets(idx)%nuTildeTab(nPts))

        radialInlets(idx)%active = .true.
        radialInlets(idx)%famName = famLower
        radialInlets(idx)%famID = fid
        radialInlets(idx)%nPts = nPts
        radialInlets(idx)%rTab = rTab
        radialInlets(idx)%ptTab = ptTab
        radialInlets(idx)%ttTab = ttTab
        radialInlets(idx)%alphaRadTab = alphaDegTab * (pi / 180.0_realType)
        radialInlets(idx)%phiRadTab = phiDegTab * (pi / 180.0_realType)
        radialInlets(idx)%nuTildeTab = nuTildeTab

        anorm = sqrt(max(eps, sum(axisIn**2)))
        radialInlets(idx)%axis = axisIn / anorm
        radialInlets(idx)%origin = originIn

        call applySingleRadialInlet(idx)

        if (myID == 0) then
            print "(a,a,a,i4,a,2f9.5,a)", "# TurboBC radial inlet registered: ", trim(famLower), &
                " (nPts=", nPts, ", r=[", rTab(1), rTab(nPts), "] m)"
        end if
    end subroutine setRadialInletProfile

    subroutine setRadialEquilibriumOutflow(famNameIn, pMidSI, relax, nBands, axisIn, originIn)
        !
        ! Register (or replace) a radial-equilibrium subsonic outflow anchored at p(r_mid) = pMidSI.
        !
        use turboBCData
        use communication, only: myID
        use utils, only: convertToLowerCase, terminate
        implicit none

        character(len=*), intent(in) :: famNameIn
        real(kind=realType), intent(in) :: pMidSI, relax
        integer(kind=intType), intent(in) :: nBands
        real(kind=realType), intent(in) :: axisIn(3), originIn(3)

        character(len=maxCGNSNameLen) :: famLower
        integer(kind=intType) :: idx, i, fid
        real(kind=realType) :: anorm

        famLower = adjustl(famNameIn)
        call convertToLowerCase(famLower)
        fid = findFamilyID(famLower)
        if (fid == 0) then
            call terminate("setRadialEquilibriumOutflow", "Unknown surface family: "//trim(famLower))
        end if

        idx = 0
        do i = 1, nRadEqOutflows
            if (radEqOutflows(i)%active .and. radEqOutflows(i)%famID == fid) then
                idx = i
                exit
            end if
        end do
        if (idx == 0) then
            nRadEqOutflows = nRadEqOutflows + 1
            if (nRadEqOutflows > maxRadEqOutflows) then
                call terminate("setRadialEquilibriumOutflow", "Exceeded maxRadEqOutflows")
            end if
            idx = nRadEqOutflows
        end if

        radEqOutflows(idx)%active = .true.
        radEqOutflows(idx)%initialized = .false.
        radEqOutflows(idx)%famName = famLower
        radEqOutflows(idx)%famID = fid
        radEqOutflows(idx)%pMidSI = pMidSI
        radEqOutflows(idx)%relax = min(one, max(1.0e-3_realType, relax))
        radEqOutflows(idx)%nBands = max(4_intType, nBands)
        anorm = sqrt(max(eps, sum(axisIn**2)))
        radEqOutflows(idx)%axis = axisIn / anorm
        radEqOutflows(idx)%origin = originIn

        ! Initialize uniform p = pMidSI across the outlet family until flow updates run
        call setConstantOutflowPressure(fid, pMidSI)

        if (myID == 0) then
            print "(a,a,a,f10.2,a,f5.2,a,i3,a)", "# TurboBC radial equilibrium registered: ", trim(famLower), &
                " (p_mid=", pMidSI, " Pa, relax=", radEqOutflows(idx)%relax, ", nBands=", radEqOutflows(idx)%nBands, ")"
        end if
    end subroutine setRadialEquilibriumOutflow

    subroutine addMixingPlane(upFamIn, downFamIn, nBands, relax, machLimit, &
                              turbTransfer, axisIn, originIn)
        !
        ! Register an inter-row constant-area mixed-out mixing plane connecting
        ! upstream outflow family upFamIn <-> downstream inflow family downFamIn.
        !
        use turboBCData
        use communication, only: myID
        use utils, only: convertToLowerCase, terminate
        implicit none

        character(len=*), intent(in) :: upFamIn, downFamIn
        integer(kind=intType), intent(in) :: nBands
        real(kind=realType), intent(in) :: relax, machLimit
        logical, intent(in) :: turbTransfer
        real(kind=realType), intent(in) :: axisIn(3), originIn(3)

        character(len=maxCGNSNameLen) :: upLower, downLower
        integer(kind=intType) :: idx, i, upID, downID
        real(kind=realType) :: anorm

        upLower = adjustl(upFamIn)
        downLower = adjustl(downFamIn)
        call convertToLowerCase(upLower)
        call convertToLowerCase(downLower)

        upID = findFamilyID(upLower)
        downID = findFamilyID(downLower)
        if (upID == 0) call terminate("addMixingPlane", "Unknown upstream family: "//trim(upLower))
        if (downID == 0) call terminate("addMixingPlane", "Unknown downstream family: "//trim(downLower))

        idx = 0
        do i = 1, nMixingPlanes
            if (mixingPlanes(i)%active .and. &
                mixingPlanes(i)%upFamID == upID .and. &
                mixingPlanes(i)%downFamID == downID) then
                idx = i
                exit
            end if
        end do
        if (idx == 0) then
            nMixingPlanes = nMixingPlanes + 1
            if (nMixingPlanes > maxMixingPlanes) then
                call terminate("addMixingPlane", "Exceeded maxMixingPlanes")
            end if
            idx = nMixingPlanes
        end if

        mixingPlanes(idx)%active = .true.
        mixingPlanes(idx)%initialized = .false.
        mixingPlanes(idx)%upFamName = upLower
        mixingPlanes(idx)%downFamName = downLower
        mixingPlanes(idx)%upFamID = upID
        mixingPlanes(idx)%downFamID = downID
        mixingPlanes(idx)%nBands = max(4_intType, nBands)
        mixingPlanes(idx)%relax = min(one, max(1.0e-3_realType, relax))
        mixingPlanes(idx)%machLimit = max(1.0e-4_realType, machLimit)
        mixingPlanes(idx)%turbTransfer = turbTransfer
        anorm = sqrt(max(eps, sum(axisIn**2)))
        mixingPlanes(idx)%axis = axisIn / anorm
        mixingPlanes(idx)%origin = originIn

        if (myID == 0) then
            print "(a,a,a,a,a,i3,a,f5.2,a)", "# TurboBC mixing plane registered: ", &
                trim(upLower), " <-> ", trim(downLower), &
                " (nBands=", mixingPlanes(idx)%nBands, ", relax=", mixingPlanes(idx)%relax, ")"
        end if
    end subroutine addMixingPlane

    subroutine getMixingPlaneMassFlows(mpIndex, mdotUp, mdotDown)
        use turboBCData, only: nMixingPlanes, mixingPlanes
        implicit none
        integer(kind=intType), intent(in) :: mpIndex
        real(kind=realType), intent(out) :: mdotUp, mdotDown
        if (mpIndex >= 1 .and. mpIndex <= nMixingPlanes) then
            mdotUp = mixingPlanes(mpIndex)%mdotUp
            mdotDown = mixingPlanes(mpIndex)%mdotDown
        else
            mdotUp = zero
            mdotDown = zero
        end if
    end subroutine getMixingPlaneMassFlows

    ! =========================================================================
    ! Solver hooks
    ! =========================================================================

    subroutine reapplyTurboBCs()
        !
        ! Called at the end of setBCDataFineGrid so that ADflow's default CGNS BCData
        ! loading never overwrites registered radial inlets, radial equilibrium, or
        ! cached mixing-plane profiles.
        !
        use turboBCData
        implicit none
        integer(kind=intType) :: i

        do i = 1, nRadialInlets
            if (radialInlets(i)%active) call applySingleRadialInlet(i)
        end do

        do i = 1, nRadEqOutflows
            if (radEqOutflows(i)%active) then
                if (radEqOutflows(i)%initialized .and. radEqOutflows(i)%nValid > 0) then
                    call applyProfileOutflowPressure(radEqOutflows(i)%famID, &
                                                     radEqOutflows(i)%axis, &
                                                     radEqOutflows(i)%origin, &
                                                     radEqOutflows(i)%nValid, &
                                                     radEqOutflows(i)%rBand, &
                                                     radEqOutflows(i)%pBandSI)
                else
                    call setConstantOutflowPressure(radEqOutflows(i)%famID, &
                                                    radEqOutflows(i)%pMidSI)
                end if
            end if
        end do

        do i = 1, nMixingPlanes
            if (mixingPlanes(i)%active .and. mixingPlanes(i)%initialized) then
                if (mixingPlanes(i)%nUpValid > 0) then
                    call applyProfileInlet(mixingPlanes(i)%downFamID, &
                                           mixingPlanes(i)%axis, &
                                           mixingPlanes(i)%origin, &
                                           mixingPlanes(i)%nUpValid, &
                                           mixingPlanes(i)%rUp, &
                                           mixingPlanes(i)%ptUp, &
                                           mixingPlanes(i)%ttUp, &
                                           mixingPlanes(i)%daUp, &
                                           mixingPlanes(i)%drUp, &
                                           mixingPlanes(i)%dtUp, &
                                           mixingPlanes(i)%nuUp, &
                                           mixingPlanes(i)%turbTransfer)
                end if
                if (mixingPlanes(i)%nDownValid > 0) then
                    call applyProfileOutflowPressure(mixingPlanes(i)%upFamID, &
                                                     mixingPlanes(i)%axis, &
                                                     mixingPlanes(i)%origin, &
                                                     mixingPlanes(i)%nDownValid, &
                                                     mixingPlanes(i)%rDown, &
                                                     mixingPlanes(i)%psDown)
                end if
            end if
        end do
    end subroutine reapplyTurboBCs

    subroutine updateTurboBCs(level, forceUpdate)
        !
        ! Called once per outer nonlinear iteration in solveState (before RK/DADI/ANK/NK step)
        ! so that every GMRES Krylov solve sees frozen, consistent BCs while outer steps
        ! converge the mixing planes and radial equilibrium smoothly.
        !
        use turboBCData
        implicit none
        integer(kind=intType), intent(in) :: level
        logical, intent(in) :: forceUpdate

        integer(kind=intType) :: i

        if (nRadialInlets == 0 .and. nRadEqOutflows == 0 .and. nMixingPlanes == 0) return

        ! Always ensure fixed radial inlets are intact on forceUpdate
        if (forceUpdate) then
            do i = 1, nRadialInlets
                if (radialInlets(i)%active) call applySingleRadialInlet(i)
            end do
        end if

        if (turboBCFreezeUpdates .and. (.not. forceUpdate)) return

        if (.not. forceUpdate) then
            turboBCUpdateCounter = turboBCUpdateCounter + 1
            if (mod(turboBCUpdateCounter - 1, turboBCUpdateFreq) /= 0) return
        end if

        ! Update radial-equilibrium outflows
        do i = 1, nRadEqOutflows
            if (radEqOutflows(i)%active) call updateSingleRadEq(i, level)
        end do

        ! Update mixing planes
        do i = 1, nMixingPlanes
            if (mixingPlanes(i)%active) call updateSingleMixingPlane(i, level)
        end do
    end subroutine updateTurboBCs

    ! =========================================================================
    ! Spanwise plane extraction for exact post-processing (exposed via f2py)
    ! =========================================================================

    subroutine extractPlaneSpanwise(famNameIn, nBands, axisIn, originIn, machLimit, &
                                    outTable, nValidOut, mdotPassage, mdotFull)
        !
        ! Compute constant-area mixed-out spanwise bands on family famNameIn (level 1, sps 1).
        ! Columns of outTable(16, nBands) in SI units (angles in degrees):
        !   1: r [m]
        !   2: rho [kg/m^3]
        !   3: P [Pa]
        !   4: Pt [Pa]
        !   5: Ts [K]
        !   6: Tt [K]
        !   7: Va [m/s] (axial along +axis)
        !   8: Vr [m/s]
        !   9: Vt [m/s] (absolute tangential along e_theta = axis x e_r)
        !  10: M [-] (absolute Mach)
        !  11: alpha_deg [deg] (atan2(Vt, Va))
        !  12: beta_deg [deg] (atan2(Vt - omega*r, Va))
        !  13: nuTilde [m^2/s]
        !  14: area_band [m^2] (passage area)
        !  15: mdot_band [kg/s] (passage mass flow)
        !  16: swirl_term [Pa/m] (<rho * Vt^2 / r>)
        !
        use utils, only: convertToLowerCase, terminate
        implicit none

        character(len=*), intent(in) :: famNameIn
        integer(kind=intType), intent(in) :: nBands
        real(kind=realType), intent(in) :: axisIn(3), originIn(3), machLimit
        real(kind=realType), intent(out) :: outTable(16, nBands)
        integer(kind=intType), intent(out) :: nValidOut
        real(kind=realType), intent(out) :: mdotPassage, mdotFull

        character(len=maxCGNSNameLen) :: famLower
        integer(kind=intType) :: fid, nSlicesFam
        real(kind=realType) :: axis(3), anorm, omegaAx

        famLower = adjustl(famNameIn)
        call convertToLowerCase(famLower)
        fid = findFamilyID(famLower)
        if (fid == 0) call terminate("extractPlaneSpanwise", "Unknown family: "//trim(famLower))

        anorm = sqrt(max(eps, sum(axisIn**2)))
        axis = axisIn / anorm

        call computePlaneMixedOut(fid, 1_intType, nBands, axis, originIn, machLimit, &
                                  outTable, nValidOut, mdotPassage, nSlicesFam, omegaAx)
        mdotFull = mdotPassage * real(max(1_intType, nSlicesFam), realType)
    end subroutine extractPlaneSpanwise

    ! =========================================================================
    ! Internal implementation helpers
    ! =========================================================================

    integer(kind=intType) function findFamilyID(famLower) result(fid)
        use surfaceFamilies, only: famNames
        use utils, only: convertToLowerCase
        implicit none
        character(len=*), intent(in) :: famLower
        character(len=maxCGNSNameLen) :: tmp
        integer(kind=intType) :: i

        fid = 0
        if (.not. allocated(famNames)) return
        do i = 1, size(famNames)
            tmp = adjustl(famNames(i))
            call convertToLowerCase(tmp)
            if (trim(tmp) == trim(famLower)) then
                fid = i
                return
            end if
        end do
    end function findFamilyID

    subroutine getCylBasis(pt, axis, origin, r, ea, er, et)
        implicit none
        real(kind=realType), intent(in) :: pt(3), axis(3), origin(3)
        real(kind=realType), intent(out) :: r, ea(3), er(3), et(3)
        real(kind=realType) :: rel(3), xa, rvec(3)

        ea = axis
        rel = pt - origin
        xa = dot_product(rel, ea)
        rvec = rel - xa * ea
        r = sqrt(sum(rvec**2))
        if (r > 1.0e-14_realType) then
            er = rvec / r
        else
            if (abs(ea(1)) < 0.9_realType) then
                er = (/one, zero, zero/) - ea(1) * ea
            else
                er = (/zero, one, zero/) - ea(2) * ea
            end if
            er = er / sqrt(max(eps, sum(er**2)))
        end if
        ! Right-handed e_theta = e_axis x e_r
        et(1) = ea(2) * er(3) - ea(3) * er(2)
        et(2) = ea(3) * er(1) - ea(1) * er(3)
        et(3) = ea(1) * er(2) - ea(2) * er(1)
    end subroutine getCylBasis

    subroutine getFaceCenterAndInterior(blk, level, sps, mm, i, j, xc, dA, ii, jj, kk)
        !
        ! Compute face centroid xc(1:3), face area dA (from metric vectors si/sj/sk),
        ! and 1st interior cell index (ii, jj, kk) for boundary subface mm at 2D face (i, j).
        !
        use block, only: flowDoms
        implicit none
        integer(kind=intType), intent(in) :: blk, level, sps, mm, i, j
        real(kind=realType), intent(out) :: xc(3), dA
        integer(kind=intType), intent(out) :: ii, jj, kk

        integer(kind=intType) :: faceID, il, jl, kl, iN0, iN1, jN0, jN1
        real(kind=realType) :: sVec(3)

        faceID = flowDoms(blk, level, sps)%BCFaceID(mm)
        il = flowDoms(blk, level, sps)%il
        jl = flowDoms(blk, level, sps)%jl
        kl = flowDoms(blk, level, sps)%kl

        ! Clamp nodal indices to valid [1..il/jl/kl] for safety on corner halo entries
        select case (faceID)
        case (iMin)
            iN0 = max(1_intType, min(jl - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(1, iN0, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(1, iN1, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(1, iN0, jN1, 1:3) + &
                           flowDoms(blk, level, sps)%x(1, iN1, jN1, 1:3))
            ii = 2; jj = max(2_intType, min(jl, i)); kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%si(1, jj, kk, 1:3)
        case (iMax)
            iN0 = max(1_intType, min(jl - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(il, iN0, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(il, iN1, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(il, iN0, jN1, 1:3) + &
                           flowDoms(blk, level, sps)%x(il, iN1, jN1, 1:3))
            ii = il; jj = max(2_intType, min(jl, i)); kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%si(il, jj, kk, 1:3)
        case (jMin)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(iN0, 1, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN1, 1, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN0, 1, jN1, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN1, 1, jN1, 1:3))
            ii = max(2_intType, min(il, i)); jj = 2; kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%sj(ii, 1, kk, 1:3)
        case (jMax)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(iN0, jl, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN1, jl, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN0, jl, jN1, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN1, jl, jN1, 1:3))
            ii = max(2_intType, min(il, i)); jj = jl; kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%sj(ii, jl, kk, 1:3)
        case (kMin)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(jl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(iN0, jN0, 1, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN1, jN0, 1, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN0, jN1, 1, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN1, jN1, 1, 1:3))
            ii = max(2_intType, min(il, i)); jj = max(2_intType, min(jl, j)); kk = 2
            sVec = flowDoms(blk, level, sps)%sk(ii, jj, 1, 1:3)
        case (kMax)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(jl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(iN0, jN0, kl, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN1, jN0, kl, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN0, jN1, kl, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN1, jN1, kl, 1:3))
            ii = max(2_intType, min(il, i)); jj = max(2_intType, min(jl, j)); kk = kl
            sVec = flowDoms(blk, level, sps)%sk(ii, jj, kl, 1:3)
        case default
            xc = zero; sVec = zero; ii = 2; jj = 2; kk = 2
        end select
        dA = sqrt(sum(sVec**2))
    end subroutine getFaceCenterAndInterior

    subroutine getFaceRadialBounds(blk, level, sps, mm, i, j, axis, origin, rMinF, rMaxF)
        !
        ! Compute minimum and maximum cylindrical radius among the 4 vertices of face (i, j)
        ! so adaptive mesh-layer radial clustering scales automatically from y+=1 to midspan.
        !
        use block, only: flowDoms
        implicit none
        integer(kind=intType), intent(in) :: blk, level, sps, mm, i, j
        real(kind=realType), intent(in) :: axis(3), origin(3)
        real(kind=realType), intent(out) :: rMinF, rMaxF

        integer(kind=intType) :: faceID, il, jl, kl, iN0, iN1, jN0, jN1, v
        real(kind=realType) :: pts(3, 4), r, ea(3), er(3), et(3)

        faceID = flowDoms(blk, level, sps)%BCFaceID(mm)
        il = flowDoms(blk, level, sps)%il
        jl = flowDoms(blk, level, sps)%jl
        kl = flowDoms(blk, level, sps)%kl

        select case (faceID)
        case (iMin)
            iN0 = max(1_intType, min(jl - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            pts(:, 1) = flowDoms(blk, level, sps)%x(1, iN0, jN0, 1:3)
            pts(:, 2) = flowDoms(blk, level, sps)%x(1, iN1, jN0, 1:3)
            pts(:, 3) = flowDoms(blk, level, sps)%x(1, iN0, jN1, 1:3)
            pts(:, 4) = flowDoms(blk, level, sps)%x(1, iN1, jN1, 1:3)
        case (iMax)
            iN0 = max(1_intType, min(jl - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            pts(:, 1) = flowDoms(blk, level, sps)%x(il, iN0, jN0, 1:3)
            pts(:, 2) = flowDoms(blk, level, sps)%x(il, iN1, jN0, 1:3)
            pts(:, 3) = flowDoms(blk, level, sps)%x(il, iN0, jN1, 1:3)
            pts(:, 4) = flowDoms(blk, level, sps)%x(il, iN1, jN1, 1:3)
        case (jMin)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            pts(:, 1) = flowDoms(blk, level, sps)%x(iN0, 1, jN0, 1:3)
            pts(:, 2) = flowDoms(blk, level, sps)%x(iN1, 1, jN0, 1:3)
            pts(:, 3) = flowDoms(blk, level, sps)%x(iN0, 1, jN1, 1:3)
            pts(:, 4) = flowDoms(blk, level, sps)%x(iN1, 1, jN1, 1:3)
        case (jMax)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            pts(:, 1) = flowDoms(blk, level, sps)%x(iN0, jl, jN0, 1:3)
            pts(:, 2) = flowDoms(blk, level, sps)%x(iN1, jl, jN0, 1:3)
            pts(:, 3) = flowDoms(blk, level, sps)%x(iN0, jl, jN1, 1:3)
            pts(:, 4) = flowDoms(blk, level, sps)%x(iN1, jl, jN1, 1:3)
        case (kMin)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(jl - 1, j - 1)); jN1 = jN0 + 1
            pts(:, 1) = flowDoms(blk, level, sps)%x(iN0, jN0, 1, 1:3)
            pts(:, 2) = flowDoms(blk, level, sps)%x(iN1, jN0, 1, 1:3)
            pts(:, 3) = flowDoms(blk, level, sps)%x(iN0, jN1, 1, 1:3)
            pts(:, 4) = flowDoms(blk, level, sps)%x(iN1, jN1, 1, 1:3)
        case (kMax)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(jl - 1, j - 1)); jN1 = jN0 + 1
            pts(:, 1) = flowDoms(blk, level, sps)%x(iN0, jN0, kl, 1:3)
            pts(:, 2) = flowDoms(blk, level, sps)%x(iN1, jN0, kl, 1:3)
            pts(:, 3) = flowDoms(blk, level, sps)%x(iN0, jN1, kl, 1:3)
            pts(:, 4) = flowDoms(blk, level, sps)%x(iN1, jN1, kl, 1:3)
        case default
            pts = zero
        end select

        rMinF = 1.0e30_realType
        rMaxF = -1.0e30_realType
        do v = 1, 4
            call getCylBasis(pts(:, v), axis, origin, r, ea, er, et)
            rMinF = min(rMinF, r)
            rMaxF = max(rMaxF, r)
        end do
    end subroutine getFaceRadialBounds

    real(kind=realType) function interp1DClamped(n, xTab, yTab, xq) result(yq)
        implicit none
        integer(kind=intType), intent(in) :: n
        real(kind=realType), intent(in) :: xTab(n), yTab(n), xq
        integer(kind=intType) :: lo, hi, mid
        real(kind=realType) :: t, dx

        if (n <= 1) then
            yq = yTab(1)
            return
        end if
        if (xq <= xTab(1)) then
            yq = yTab(1)
            return
        end if
        if (xq >= xTab(n)) then
            yq = yTab(n)
            return
        end if

        lo = 1
        hi = n
        do while (hi - lo > 1)
            mid = (lo + hi) / 2
            if (xTab(mid) <= xq) then
                lo = mid
            else
                hi = mid
            end if
        end do

        dx = xTab(hi) - xTab(lo)
        if (abs(dx) > 1.0e-30_realType) then
            t = (xq - xTab(lo)) / dx
            yq = (one - t) * yTab(lo) + t * yTab(hi)
        else
            yq = half * (yTab(lo) + yTab(hi))
        end if
    end function interp1DClamped

    subroutine applySingleRadialInlet(idx)
        use turboBCData, only: radialInlets
        use block, only: flowDoms, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, TRef, HRef, muRef, rhoRef, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: idx

        integer(kind=intType) :: nLevels, level, sps, nn, mm, i, j, ii, jj, kk
        integer(kind=intType) :: iBeg, iEnd, jBeg, jEnd, fid, nPts
        real(kind=realType) :: xc(3), dADum, r, ea(3), er(3), et(3)
        real(kind=realType) :: ptSI, ttSI, alphaR, phiR, nuSI, htSI, nuRef
        real(kind=realType) :: da, dr, dt, dir(3), dmag, cpDim

        if (.not. radialInlets(idx)%active) return
        if (.not. allocated(flowDoms)) return

        fid = radialInlets(idx)%famID
        nPts = radialInlets(idx)%nPts
        nLevels = ubound(flowDoms, 2)
        nuRef = muRef / max(rhoRef, eps)
        cpDim = gammaConstant * RGasDim / (gammaConstant - one)

        do level = 1, nLevels
            do sps = 1, nTimeIntervalsSpectral
                do nn = 1, nDom
                    do mm = 1, flowDoms(nn, level, sps)%nBocos
                        if (flowDoms(nn, level, sps)%BCType(mm) /= SubsonicInflow) cycle
                        if (flowDoms(nn, level, sps)%BCData(mm)%famID /= fid) cycle

                        flowDoms(nn, level, sps)%BCData(mm)%subsonicInletTreatment = totalConditions
                        iBeg = flowDoms(nn, level, sps)%BCData(mm)%icBeg
                        iEnd = flowDoms(nn, level, sps)%BCData(mm)%icEnd
                        jBeg = flowDoms(nn, level, sps)%BCData(mm)%jcBeg
                        jEnd = flowDoms(nn, level, sps)%BCData(mm)%jcEnd

                        do j = jBeg, jEnd
                            do i = iBeg, iEnd
                                call getFaceCenterAndInterior(nn, level, sps, mm, i, j, xc, dADum, ii, jj, kk)
                                call getCylBasis(xc, radialInlets(idx)%axis, radialInlets(idx)%origin, &
                                                 r, ea, er, et)

                                ptSI = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%ptTab, r)
                                ttSI = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%ttTab, r)
                                alphaR = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%alphaRadTab, r)
                                phiR = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%phiRadTab, r)
                                nuSI = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%nuTildeTab, r)

                                da = cos(phiR) * cos(alphaR)
                                dr = sin(phiR)
                                dt = cos(phiR) * sin(alphaR)
                                dir = da * ea + dr * er + dt * et
                                dmag = sqrt(max(eps, sum(dir**2)))
                                dir = dir / dmag

                                htSI = cpDim * ttSI
                                flowDoms(nn, level, sps)%BCData(mm)%ptInlet(i, j) = ptSI / pRef
                                flowDoms(nn, level, sps)%BCData(mm)%ttInlet(i, j) = ttSI / TRef
                                flowDoms(nn, level, sps)%BCData(mm)%htInlet(i, j) = htSI / HRef
                                flowDoms(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j) = dir(1)
                                flowDoms(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j) = dir(2)
                                flowDoms(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j) = dir(3)

                                if (equations == RANSEquations .and. nt2 >= nt1) then
                                    if (associated(flowDoms(nn, level, sps)%BCData(mm)%turbInlet)) then
                                        flowDoms(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = nuSI / nuRef
                                    end if
                                end if
                            end do
                        end do
                    end do
                end do
            end do
        end do
    end subroutine applySingleRadialInlet

    subroutine setConstantOutflowPressure(fid, pSI)
        use block, only: flowDoms, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef
        implicit none
        integer(kind=intType), intent(in) :: fid
        real(kind=realType), intent(in) :: pSI

        integer(kind=intType) :: nLevels, level, sps, nn, mm

        if (.not. allocated(flowDoms)) return
        nLevels = ubound(flowDoms, 2)
        do level = 1, nLevels
            do sps = 1, nTimeIntervalsSpectral
                do nn = 1, nDom
                    do mm = 1, flowDoms(nn, level, sps)%nBocos
                        if (flowDoms(nn, level, sps)%BCType(mm) /= SubsonicOutflow) cycle
                        if (flowDoms(nn, level, sps)%BCData(mm)%famID /= fid) cycle
                        flowDoms(nn, level, sps)%BCData(mm)%ps = pSI / pRef
                    end do
                end do
            end do
        end do
    end subroutine setConstantOutflowPressure

    subroutine applyProfileOutflowPressure(fid, axis, origin, nPts, rProf, pProfSI)
        use block, only: flowDoms, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef
        implicit none
        integer(kind=intType), intent(in) :: fid, nPts
        real(kind=realType), intent(in) :: axis(3), origin(3)
        real(kind=realType), intent(in) :: rProf(nPts), pProfSI(nPts)

        integer(kind=intType) :: nLevels, level, sps, nn, mm, i, j, ii, jj, kk
        integer(kind=intType) :: iBeg, iEnd, jBeg, jEnd
        real(kind=realType) :: xc(3), dADum, r, ea(3), er(3), et(3), pSI

        if (.not. allocated(flowDoms)) return
        nLevels = ubound(flowDoms, 2)
        do level = 1, nLevels
            do sps = 1, nTimeIntervalsSpectral
                do nn = 1, nDom
                    do mm = 1, flowDoms(nn, level, sps)%nBocos
                        if (flowDoms(nn, level, sps)%BCType(mm) /= SubsonicOutflow) cycle
                        if (flowDoms(nn, level, sps)%BCData(mm)%famID /= fid) cycle
                        iBeg = flowDoms(nn, level, sps)%BCData(mm)%icBeg
                        iEnd = flowDoms(nn, level, sps)%BCData(mm)%icEnd
                        jBeg = flowDoms(nn, level, sps)%BCData(mm)%jcBeg
                        jEnd = flowDoms(nn, level, sps)%BCData(mm)%jcEnd
                        do j = jBeg, jEnd
                            do i = iBeg, iEnd
                                call getFaceCenterAndInterior(nn, level, sps, mm, i, j, xc, dADum, ii, jj, kk)
                                call getCylBasis(xc, axis, origin, r, ea, er, et)
                                pSI = interp1DClamped(nPts, rProf, pProfSI, r)
                                flowDoms(nn, level, sps)%BCData(mm)%ps(i, j) = pSI / pRef
                            end do
                        end do
                    end do
                end do
            end do
        end do
    end subroutine applyProfileOutflowPressure

    subroutine applyProfileInlet(fid, axis, origin, nPts, rProf, ptProf, ttProf, &
                                 daProf, drProf, dtProf, nuProf, turbTransfer)
        use block, only: flowDoms, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, TRef, HRef, muRef, rhoRef, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none
        integer(kind=intType), intent(in) :: fid, nPts
        real(kind=realType), intent(in) :: axis(3), origin(3)
        real(kind=realType), intent(in) :: rProf(nPts), ptProf(nPts), ttProf(nPts)
        real(kind=realType), intent(in) :: daProf(nPts), drProf(nPts), dtProf(nPts), nuProf(nPts)
        logical, intent(in) :: turbTransfer

        integer(kind=intType) :: nLevels, level, sps, nn, mm, i, j, ii, jj, kk
        integer(kind=intType) :: iBeg, iEnd, jBeg, jEnd
        real(kind=realType) :: xc(3), dADum, r, ea(3), er(3), et(3)
        real(kind=realType) :: ptSI, ttSI, da, dr, dt, nuSI, dir(3), dmag, htSI, cpDim, nuRef
        real(kind=realType) :: nDotD

        if (.not. allocated(flowDoms)) return
        nLevels = ubound(flowDoms, 2)
        cpDim = gammaConstant * RGasDim / (gammaConstant - one)
        nuRef = muRef / max(rhoRef, eps)

        do level = 1, nLevels
            do sps = 1, nTimeIntervalsSpectral
                do nn = 1, nDom
                    do mm = 1, flowDoms(nn, level, sps)%nBocos
                        if (flowDoms(nn, level, sps)%BCType(mm) /= SubsonicInflow) cycle
                        if (flowDoms(nn, level, sps)%BCData(mm)%famID /= fid) cycle

                        flowDoms(nn, level, sps)%BCData(mm)%subsonicInletTreatment = totalConditions
                        iBeg = flowDoms(nn, level, sps)%BCData(mm)%icBeg
                        iEnd = flowDoms(nn, level, sps)%BCData(mm)%icEnd
                        jBeg = flowDoms(nn, level, sps)%BCData(mm)%jcBeg
                        jEnd = flowDoms(nn, level, sps)%BCData(mm)%jcEnd

                        do j = jBeg, jEnd
                            do i = iBeg, iEnd
                                call getFaceCenterAndInterior(nn, level, sps, mm, i, j, xc, dADum, ii, jj, kk)
                                call getCylBasis(xc, axis, origin, r, ea, er, et)

                                ptSI = interp1DClamped(nPts, rProf, ptProf, r)
                                ttSI = interp1DClamped(nPts, rProf, ttProf, r)
                                da = interp1DClamped(nPts, rProf, daProf, r)
                                dr = interp1DClamped(nPts, rProf, drProf, r)
                                dt = interp1DClamped(nPts, rProf, dtProf, r)
                                nuSI = interp1DClamped(nPts, rProf, nuProf, r)

                                ! Guarantee strictly positive inflow component along machine axis
                                da = max(da, 0.1_realType)
                                dir = da * ea + dr * er + dt * et
                                dmag = sqrt(max(eps, sum(dir**2)))
                                dir = dir / dmag

                                ! Ensure flowDir points into domain (dot(dir, outward norm) < 0)
                                nDotD = dir(1) * flowDoms(nn, level, sps)%BCData(mm)%norm(i, j, 1) + &
                                        dir(2) * flowDoms(nn, level, sps)%BCData(mm)%norm(i, j, 2) + &
                                        dir(3) * flowDoms(nn, level, sps)%BCData(mm)%norm(i, j, 3)
                                if (nDotD > -0.05_realType) then
                                    dir = -flowDoms(nn, level, sps)%BCData(mm)%norm(i, j, 1:3)
                                    dmag = sqrt(max(eps, sum(dir**2)))
                                    dir = dir / dmag
                                end if

                                htSI = cpDim * ttSI
                                flowDoms(nn, level, sps)%BCData(mm)%ptInlet(i, j) = ptSI / pRef
                                flowDoms(nn, level, sps)%BCData(mm)%ttInlet(i, j) = ttSI / TRef
                                flowDoms(nn, level, sps)%BCData(mm)%htInlet(i, j) = htSI / HRef
                                flowDoms(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j) = dir(1)
                                flowDoms(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j) = dir(2)
                                flowDoms(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j) = dir(3)

                                if (turbTransfer .and. equations == RANSEquations .and. nt2 >= nt1) then
                                    if (associated(flowDoms(nn, level, sps)%BCData(mm)%turbInlet)) then
                                        flowDoms(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = &
                                            max(nuSI / nuRef, 1.0e-12_realType)
                                    end if
                                end if
                            end do
                        end do
                    end do
                end do
            end do
        end do
    end subroutine applyProfileInlet

    subroutine computePlaneMixedOut(fid, level, nBands, axis, origin, machLimit, &
                                    outTable, nValid, mdotPassage, nSlicesFam, omegaAx)
        !
        ! Compute constant-area mixed-out spanwise bands on family fid at grid level.
        ! MPI-collective across ADflow_comm_world.
        !
        use block, only: flowDoms, nDom
        use cgnsGrid, only: cgnsDoms
        use section, only: sections
        use communication, only: adflow_comm_world, nProc
        use flowVarRefState, only: pRef, rhoRef, muRef, uRef, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: fid, level, nBands
        real(kind=realType), intent(in) :: axis(3), origin(3), machLimit
        real(kind=realType), intent(out) :: outTable(16, nBands)
        integer(kind=intType), intent(out) :: nValid, nSlicesFam
        real(kind=realType), intent(out) :: mdotPassage, omegaAx

        integer :: ierr
        integer, allocatable :: cntsU(:), dplsU(:)
        integer(kind=intType) :: nn, mm, i, j, ii, jj, kk, b, i0, i1, j0, j1, p
        integer(kind=intType) :: locSlices, secID, cgBlk, nLocU, capU, nGlobU, nLayers, kIdx, lo, hi, mid
        real(kind=realType) :: rMinLoc, rMaxLoc, rMin, rMax, locOmega, rMinF, rMaxF, drF, rTol
        real(kind=realType) :: xc(3), r, ea(3), er(3), et(3), dA, keyR, keyDr, sumR, minDr
        real(kind=realType) :: rho, pSI, u(3), va, vr, vt, v2, ts, ht, nuSI, nuRef, cpDim, gam, gm1, govgm1
        real(kind=realType) :: m2, fac, ptLoc, ttLoc, dm, swirlLoc
        real(kind=realType) :: locSums(14, nBands), globSums(14, nBands)
        real(kind=realType) :: Ab, Rb, Fm, Fma, Fmr, Fmt, Fe, Fnu
        real(kind=realType) :: fm_a, fa_a, fr_a, ft_a, fe_a
        real(kind=realType) :: vrb, vtb, htb, vab, rhob, pb, tsb, ttb, ptb, nub, asnd, mb, Bq, Cq, disc
        real(kind=realType) :: vtot, alphaD, betaD, wRelT
        real(kind=realType), allocatable :: locR(:), locDr(:), globR(:), globDr(:), rLayer(:), tmpArr(:)
        logical :: useMixed, foundU
        integer(kind=intType) :: nInClust

        outTable = zero
        nValid = 0
        mdotPassage = zero
        nSlicesFam = 1
        omegaAx = zero

        gam = gammaConstant
        gm1 = gam - one
        govgm1 = gam / gm1
        cpDim = gam * RGasDim / gm1
        nuRef = muRef / max(rhoRef, eps)

        ! Pass 1: global radial bounds [rMin, rMax], section metadata, and local unique radial stations
        rMinLoc = 1.0e30_realType
        rMaxLoc = -1.0e30_realType
        locSlices = 0
        locOmega = zero

        capU = 128
        nLocU = 0
        allocate (locR(capU), locDr(capU))

        do nn = 1, nDom
            do mm = 1, flowDoms(nn, level, 1)%nBocos
                if (flowDoms(nn, level, 1)%BCData(mm)%famID /= fid) cycle
                secID = flowDoms(nn, level, 1)%sectionID
                if (secID >= 1) locSlices = max(locSlices, sections(secID)%nSlices)
                cgBlk = flowDoms(nn, level, 1)%cgnsBlockID
                if (abs(dot_product(cgnsDoms(cgBlk)%rotRate, axis)) > abs(locOmega)) then
                    locOmega = dot_product(cgnsDoms(cgBlk)%rotRate, axis)
                end if

                i0 = flowDoms(nn, level, 1)%BCData(mm)%inBeg + 1
                i1 = flowDoms(nn, level, 1)%BCData(mm)%inEnd
                j0 = flowDoms(nn, level, 1)%BCData(mm)%jnBeg + 1
                j1 = flowDoms(nn, level, 1)%BCData(mm)%jnEnd
                do j = j0, j1
                    do i = i0, i1
                        call getFaceCenterAndInterior(nn, level, 1_intType, mm, i, j, xc, dA, ii, jj, kk)
                        call getCylBasis(xc, axis, origin, r, ea, er, et)
                        call getFaceRadialBounds(nn, level, 1_intType, mm, i, j, axis, origin, rMinF, rMaxF)
                        drF = max(rMaxF - rMinF, 1.0e-9_realType)
                        rMinLoc = min(rMinLoc, r)
                        rMaxLoc = max(rMaxLoc, r)

                        foundU = .false.
                        do kIdx = 1, nLocU
                            if (abs(r - locR(kIdx)) <= 0.15_realType * min(drF, locDr(kIdx))) then
                                locDr(kIdx) = min(locDr(kIdx), drF)
                                foundU = .true.
                                exit
                            end if
                        end do
                        if (.not. foundU) then
                            nLocU = nLocU + 1
                            if (nLocU > capU) then
                                allocate (tmpArr(2 * capU))
                                tmpArr(1:capU) = locR(1:capU)
                                call move_alloc(tmpArr, locR)
                                allocate (tmpArr(2 * capU))
                                tmpArr(1:capU) = locDr(1:capU)
                                call move_alloc(tmpArr, locDr)
                                capU = 2 * capU
                            end if
                            locR(nLocU) = r
                            locDr(nLocU) = drF
                        end if
                    end do
                end do
            end do
        end do

        call mpi_allreduce(rMinLoc, rMin, 1, adflow_real, MPI_MIN, ADflow_comm_world, ierr)
        call mpi_allreduce(rMaxLoc, rMax, 1, adflow_real, MPI_MAX, ADflow_comm_world, ierr)
        call mpi_allreduce(locSlices, nSlicesFam, 1, adflow_integer, MPI_MAX, ADflow_comm_world, ierr)
        call mpi_allreduce(locOmega, omegaAx, 1, adflow_real, MPI_MIN, ADflow_comm_world, ierr)
        if (abs(omegaAx) < 1.0e-12_realType) then
            call mpi_allreduce(locOmega, omegaAx, 1, adflow_real, MPI_MAX, ADflow_comm_world, ierr)
        end if
        nSlicesFam = max(1_intType, nSlicesFam)

        if (rMax <= rMin) then
            deallocate (locR, locDr)
            return
        end if

        ! Gather unique radial stations across all ranks and cluster into exact mesh k-layers
        allocate (cntsU(0:nProc - 1), dplsU(0:nProc - 1))
        call mpi_allgather(int(nLocU), 1, MPI_INTEGER, cntsU, 1, MPI_INTEGER, ADflow_comm_world, ierr)
        dplsU(0) = 0
        do p = 1, nProc - 1
            dplsU(p) = dplsU(p - 1) + cntsU(p - 1)
        end do
        nGlobU = sum(cntsU)
        allocate (globR(max(1_intType, nGlobU)), globDr(max(1_intType, nGlobU)))
        call mpi_allgatherv(locR, int(nLocU), adflow_real, globR, cntsU, dplsU, adflow_real, ADflow_comm_world, ierr)
        call mpi_allgatherv(locDr, int(nLocU), adflow_real, globDr, cntsU, dplsU, adflow_real, ADflow_comm_world, ierr)

        ! Deterministic insertion sort of global radial stations
        do i = 2, nGlobU
            keyR = globR(i); keyDr = globDr(i)
            j = i - 1
            do while (j >= 1)
                if (globR(j) <= keyR) exit
                globR(j + 1) = globR(j)
                globDr(j + 1) = globDr(j)
                j = j - 1
            end do
            globR(j + 1) = keyR
            globDr(j + 1) = keyDr
        end do

        allocate (rLayer(max(1_intType, nGlobU)))
        nLayers = 0
        if (nGlobU > 0) then
            sumR = globR(1)
            minDr = globDr(1)
            nInClust = 1
            do i = 2, nGlobU
                rTol = max(0.35_realType * min(minDr, globDr(i)), 1.0e-6_realType * (rMax - rMin))
                if (globR(i) - (sumR / real(nInClust, realType)) <= rTol) then
                    sumR = sumR + globR(i)
                    minDr = min(minDr, globDr(i))
                    nInClust = nInClust + 1
                else
                    nLayers = nLayers + 1
                    rLayer(nLayers) = sumR / real(nInClust, realType)
                    sumR = globR(i)
                    minDr = globDr(i)
                    nInClust = 1
                end if
            end do
            nLayers = nLayers + 1
            rLayer(nLayers) = sumR / real(nInClust, realType)
        end if

        deallocate (locR, locDr, cntsU, dplsU, globR, globDr)
        if (nLayers < 1) then
            deallocate (rLayer)
            return
        end if

        ! Pass 2: accumulate band fluxes using exact mesh k-layers (or uniform layer grouping if nLayers > nBands)
        ! 1:A, 2:r*A, 3:Fm, 4:Fma, 5:Fmr, 6:Fmt, 7:Fe, 8:Fnu,
        ! 9:p*A, 10:rho*A, 11:Pt*A, 12:Tt*A, 13:va*A, 14:(rho*vt^2/r)*A
        locSums = zero
        do nn = 1, nDom
            do mm = 1, flowDoms(nn, level, 1)%nBocos
                if (flowDoms(nn, level, 1)%BCData(mm)%famID /= fid) cycle
                i0 = flowDoms(nn, level, 1)%BCData(mm)%inBeg + 1
                i1 = flowDoms(nn, level, 1)%BCData(mm)%inEnd
                j0 = flowDoms(nn, level, 1)%BCData(mm)%jnBeg + 1
                j1 = flowDoms(nn, level, 1)%BCData(mm)%jnEnd
                do j = j0, j1
                    do i = i0, i1
                        call getFaceCenterAndInterior(nn, level, 1_intType, mm, i, j, xc, dA, ii, jj, kk)
                        call getCylBasis(xc, axis, origin, r, ea, er, et)
                        ! Binary search for nearest detected mesh radial layer rLayer(1..nLayers)
                        if (nLayers == 1 .or. r <= rLayer(1)) then
                            kIdx = 1
                        else if (r >= rLayer(nLayers)) then
                            kIdx = nLayers
                        else
                            lo = 1; hi = nLayers
                            do while (hi - lo > 1)
                                mid = (lo + hi) / 2
                                if (rLayer(mid) <= r) then
                                    lo = mid
                                else
                                    hi = mid
                                end if
                            end do
                            if (abs(r - rLayer(lo)) <= abs(rLayer(hi) - r)) then
                                kIdx = lo
                            else
                                kIdx = hi
                            end if
                        end if
                        if (nLayers <= nBands) then
                            b = kIdx
                        else
                            b = ((kIdx - 1) * nBands) / nLayers + 1
                            b = max(1_intType, min(nBands, b))
                        end if

                        if (dA <= 1.0e-30_realType) cycle

                        rho = flowDoms(nn, level, 1)%w(ii, jj, kk, irho) * rhoRef
                        pSI = flowDoms(nn, level, 1)%p(ii, jj, kk) * pRef
                        u(1) = flowDoms(nn, level, 1)%w(ii, jj, kk, ivx) * uRef
                        u(2) = flowDoms(nn, level, 1)%w(ii, jj, kk, ivy) * uRef
                        u(3) = flowDoms(nn, level, 1)%w(ii, jj, kk, ivz) * uRef

                        va = dot_product(u, ea)
                        vr = dot_product(u, er)
                        vt = dot_product(u, et)
                        v2 = va * va + vr * vr + vt * vt
                        ts = max(pSI / max(rho * RGasDim, 1.0e-12_realType), 1.0_realType)
                        ht = cpDim * ts + half * v2
                        m2 = v2 / max(gam * RGasDim * ts, 1.0_realType)
                        fac = one + half * gm1 * m2
                        ttLoc = ts * fac
                        ptLoc = pSI * (fac**govgm1)

                        if (equations == RANSEquations .and. nt2 >= nt1) then
                            nuSI = max(flowDoms(nn, level, 1)%w(ii, jj, kk, nt1) * nuRef, zero)
                        else
                            nuSI = zero
                        end if

                        dm = rho * va * dA
                        swirlLoc = rho * vt * vt / max(r, 1.0e-6_realType)

                        locSums(1, b) = locSums(1, b) + dA
                        locSums(2, b) = locSums(2, b) + r * dA
                        locSums(3, b) = locSums(3, b) + dm
                        locSums(4, b) = locSums(4, b) + (pSI + rho * va * va) * dA
                        locSums(5, b) = locSums(5, b) + dm * vr
                        locSums(6, b) = locSums(6, b) + dm * vt
                        locSums(7, b) = locSums(7, b) + dm * ht
                        locSums(8, b) = locSums(8, b) + dm * nuSI
                        locSums(9, b) = locSums(9, b) + pSI * dA
                        locSums(10, b) = locSums(10, b) + rho * dA
                        locSums(11, b) = locSums(11, b) + ptLoc * dA
                        locSums(12, b) = locSums(12, b) + ttLoc * dA
                        locSums(13, b) = locSums(13, b) + va * dA
                        locSums(14, b) = locSums(14, b) + swirlLoc * dA
                    end do
                end do
            end do
        end do

        call mpi_allreduce(locSums, globSums, int(14 * nBands), adflow_real, MPI_SUM, ADflow_comm_world, ierr)

        ! Pass 3: solve mixed-out state per non-empty band
        nValid = 0
        mdotPassage = zero
        do b = 1, nBands
            Ab = globSums(1, b)
            if (Ab <= 1.0e-20_realType) cycle

            Rb = globSums(2, b) / Ab
            Fm = globSums(3, b)
            Fma = globSums(4, b)
            Fmr = globSums(5, b)
            Fmt = globSums(6, b)
            Fe = globSums(7, b)
            Fnu = globSums(8, b)
            mdotPassage = mdotPassage + Fm

            fm_a = Fm / Ab
            fa_a = Fma / Ab
            fr_a = Fmr / Ab
            ft_a = Fmt / Ab
            fe_a = Fe / Ab

            useMixed = .false.
            if (fm_a > 1.0e-8_realType) then
                vrb = fr_a / fm_a
                vtb = ft_a / fm_a
                htb = fe_a / fm_a
                Bq = (gam / (gam + one)) * (fa_a / fm_a)
                Cq = (gm1 / (gam + one)) * (two * htb - vrb * vrb - vtb * vtb)
                disc = Bq * Bq - Cq
                if (disc > zero) then
                    vab = Bq - sqrt(disc)
                    if (vab > zero) then
                        rhob = fm_a / vab
                        pb = fa_a - fm_a * vab
                        if (pb > zero .and. rhob > zero) then
                            tsb = pb / (rhob * RGasDim)
                            asnd = sqrt(max(gam * RGasDim * tsb, 1.0_realType))
                            if (vab / asnd >= machLimit) then
                                ttb = htb / cpDim
                                ptb = pb * ((ttb / tsb)**govgm1)
                                nub = max(Fnu / Fm, zero)
                                useMixed = .true.
                            end if
                        end if
                    end if
                end if
            end if

            if (.not. useMixed) then
                ! Safe area/flux fallback for near-wall or low-Mach bands
                pb = max(globSums(9, b) / Ab, 100.0_realType)
                rhob = max(globSums(10, b) / Ab, 1.0e-4_realType)
                vab = max(globSums(13, b) / Ab, 1.0_realType)
                if (abs(Fm) > 1.0e-10_realType) then
                    vrb = Fmr / Fm
                    vtb = Fmt / Fm
                    nub = max(Fnu / Fm, zero)
                else
                    vrb = zero
                    vtb = zero
                    nub = zero
                end if
                tsb = pb / (rhob * RGasDim)
                vtot = sqrt(vab * vab + vrb * vrb + vtb * vtb)
                ttb = max(globSums(12, b) / Ab, tsb + half * vtot * vtot / cpDim)
                ptb = max(globSums(11, b) / Ab, pb)
            end if

            asnd = sqrt(max(gam * RGasDim * tsb, 1.0_realType))
            vtot = sqrt(vab * vab + vrb * vrb + vtb * vtb)
            mb = vtot / asnd
            alphaD = atan2(vtb, max(vab, 1.0e-8_realType)) * (180.0_realType / pi)
            wRelT = vtb - omegaAx * Rb
            betaD = atan2(wRelT, max(vab, 1.0e-8_realType)) * (180.0_realType / pi)

            nValid = nValid + 1
            outTable(1, nValid) = Rb
            outTable(2, nValid) = rhob
            outTable(3, nValid) = pb
            outTable(4, nValid) = ptb
            outTable(5, nValid) = tsb
            outTable(6, nValid) = ttb
            outTable(7, nValid) = vab
            outTable(8, nValid) = vrb
            outTable(9, nValid) = vtb
            outTable(10, nValid) = mb
            outTable(11, nValid) = alphaD
            outTable(12, nValid) = betaD
            outTable(13, nValid) = nub
            outTable(14, nValid) = Ab
            outTable(15, nValid) = Fm
            outTable(16, nValid) = globSums(14, b) / Ab
        end do
        deallocate (rLayer)
    end subroutine computePlaneMixedOut

    subroutine updateSingleRadEq(idx, level)
        use turboBCData, only: radEqOutflows
        implicit none
        integer(kind=intType), intent(in) :: idx, level

        integer(kind=intType) :: nB, nValid, nSlicesFam, b, iMid
        real(kind=realType), allocatable :: tbl(:, :), rNew(:), pNew(:)
        real(kind=realType) :: mdotP, omegaAx, rMid, sMid, dr, rel, pOld

        nB = radEqOutflows(idx)%nBands
        allocate (tbl(16, nB))

        call computePlaneMixedOut(radEqOutflows(idx)%famID, level, nB, &
                                  radEqOutflows(idx)%axis, radEqOutflows(idx)%origin, &
                                  0.03_realType, tbl, nValid, mdotP, nSlicesFam, omegaAx)
        if (nValid < 1) then
            deallocate (tbl)
            return
        end if

        allocate (rNew(nValid), pNew(nValid))
        rNew(1:nValid) = tbl(1, 1:nValid)

        ! Integrate dp/dr = <rho * Vt^2 / r> outward and inward from r_mid = 0.5*(r_1 + r_N)
        rMid = half * (rNew(1) + rNew(nValid))
        iMid = 1
        do b = 1, nValid - 1
            if (rNew(b) <= rMid .and. rNew(b + 1) >= rMid) then
                iMid = b
                exit
            end if
        end do

        if (nValid == 1) then
            pNew(1) = radEqOutflows(idx)%pMidSI
        else
            sMid = interp1DClamped(nValid, rNew, tbl(16, 1:nValid), rMid)
            ! Anchor adjacent bands around rMid
            pNew(iMid) = radEqOutflows(idx)%pMidSI - half * (tbl(16, iMid) + sMid) * (rMid - rNew(iMid))
            pNew(iMid + 1) = radEqOutflows(idx)%pMidSI + half * (sMid + tbl(16, iMid + 1)) * (rNew(iMid + 1) - rMid)

            ! Integrate outward (iMid+2 .. nValid)
            do b = iMid + 2, nValid
                dr = rNew(b) - rNew(b - 1)
                pNew(b) = pNew(b - 1) + half * (tbl(16, b - 1) + tbl(16, b)) * dr
            end do
            ! Integrate inward (iMid-1 .. 1)
            do b = iMid - 1, 1, -1
                dr = rNew(b + 1) - rNew(b)
                pNew(b) = pNew(b + 1) - half * (tbl(16, b) + tbl(16, b + 1)) * dr
            end do
        end if

        ! Clamp positive pressures for physical safety
        do b = 1, nValid
            pNew(b) = max(pNew(b), 0.2_realType * radEqOutflows(idx)%pMidSI)
        end do

        ! Under-relax against previous cached profile
        if (radEqOutflows(idx)%initialized .and. radEqOutflows(idx)%nValid > 0) then
            rel = radEqOutflows(idx)%relax
            do b = 1, nValid
                pOld = interp1DClamped(radEqOutflows(idx)%nValid, radEqOutflows(idx)%rBand, &
                                       radEqOutflows(idx)%pBandSI, rNew(b))
                pNew(b) = (one - rel) * pOld + rel * pNew(b)
            end do
        end if

        if (allocated(radEqOutflows(idx)%rBand)) deallocate (radEqOutflows(idx)%rBand)
        if (allocated(radEqOutflows(idx)%pBandSI)) deallocate (radEqOutflows(idx)%pBandSI)
        allocate (radEqOutflows(idx)%rBand(nValid), radEqOutflows(idx)%pBandSI(nValid))
        radEqOutflows(idx)%nValid = nValid
        radEqOutflows(idx)%rBand = rNew
        radEqOutflows(idx)%pBandSI = pNew
        radEqOutflows(idx)%initialized = .true.

        call applyProfileOutflowPressure(radEqOutflows(idx)%famID, &
                                         radEqOutflows(idx)%axis, &
                                         radEqOutflows(idx)%origin, &
                                         nValid, rNew, pNew)

        deallocate (tbl, rNew, pNew)
    end subroutine updateSingleRadEq

    subroutine updateSingleMixingPlane(idx, level)
        use turboBCData, only: mixingPlanes
        implicit none
        integer(kind=intType), intent(in) :: idx, level

        integer(kind=intType) :: nB, nUp, nDn, nSlUp, nSlDn, b
        real(kind=realType), allocatable :: tblUp(:, :), tblDn(:, :)
        real(kind=realType), allocatable :: rU(:), ptU(:), ttU(:), daU(:), drU(:), dtU(:), nuU(:)
        real(kind=realType), allocatable :: rD(:), psD(:)
        real(kind=realType) :: mdotUpP, mdotDnP, omUp, omDn, vmag, rel
        real(kind=realType) :: oldVal, dmag

        nB = mixingPlanes(idx)%nBands
        allocate (tblUp(16, nB), tblDn(16, nB))

        call computePlaneMixedOut(mixingPlanes(idx)%upFamID, level, nB, &
                                  mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                  mixingPlanes(idx)%machLimit, tblUp, nUp, mdotUpP, nSlUp, omUp)
        call computePlaneMixedOut(mixingPlanes(idx)%downFamID, level, nB, &
                                  mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                  mixingPlanes(idx)%machLimit, tblDn, nDn, mdotDnP, nSlDn, omDn)

        mixingPlanes(idx)%mdotUp = mdotUpP * real(nSlUp, realType)
        mixingPlanes(idx)%mdotDown = mdotDnP * real(nSlDn, realType)

        if (nUp < 1 .or. nDn < 1) then
            deallocate (tblUp, tblDn)
            return
        end if

        allocate (rU(nUp), ptU(nUp), ttU(nUp), daU(nUp), drU(nUp), dtU(nUp), nuU(nUp))
        allocate (rD(nDn), psD(nDn))

        do b = 1, nUp
            rU(b) = tblUp(1, b)
            ptU(b) = tblUp(4, b)
            ttU(b) = tblUp(6, b)
            vmag = sqrt(max(eps, tblUp(7, b)**2 + tblUp(8, b)**2 + tblUp(9, b)**2))
            daU(b) = max(tblUp(7, b) / vmag, 0.1_realType)
            drU(b) = tblUp(8, b) / vmag
            dtU(b) = tblUp(9, b) / vmag
            dmag = sqrt(max(eps, daU(b)**2 + drU(b)**2 + dtU(b)**2))
            daU(b) = daU(b) / dmag
            drU(b) = drU(b) / dmag
            dtU(b) = dtU(b) / dmag
            nuU(b) = tblUp(13, b)
        end do

        do b = 1, nDn
            rD(b) = tblDn(1, b)
            psD(b) = tblDn(3, b)
        end do

        ! Under-relax if already initialized
        if (mixingPlanes(idx)%initialized) then
            rel = mixingPlanes(idx)%relax
            if (mixingPlanes(idx)%nUpValid > 0) then
                do b = 1, nUp
                    oldVal = interp1DClamped(mixingPlanes(idx)%nUpValid, mixingPlanes(idx)%rUp, mixingPlanes(idx)%ptUp, rU(b))
                    ptU(b) = (one - rel) * oldVal + rel * ptU(b)

                    oldVal = interp1DClamped(mixingPlanes(idx)%nUpValid, mixingPlanes(idx)%rUp, mixingPlanes(idx)%ttUp, rU(b))
                    ttU(b) = (one - rel) * oldVal + rel * ttU(b)

                    oldVal = interp1DClamped(mixingPlanes(idx)%nUpValid, mixingPlanes(idx)%rUp, mixingPlanes(idx)%daUp, rU(b))
                    daU(b) = (one - rel) * oldVal + rel * daU(b)

                    oldVal = interp1DClamped(mixingPlanes(idx)%nUpValid, mixingPlanes(idx)%rUp, mixingPlanes(idx)%drUp, rU(b))
                    drU(b) = (one - rel) * oldVal + rel * drU(b)

                    oldVal = interp1DClamped(mixingPlanes(idx)%nUpValid, mixingPlanes(idx)%rUp, mixingPlanes(idx)%dtUp, rU(b))
                    dtU(b) = (one - rel) * oldVal + rel * dtU(b)

                    dmag = sqrt(max(eps, daU(b)**2 + drU(b)**2 + dtU(b)**2))
                    daU(b) = daU(b) / dmag; drU(b) = drU(b) / dmag; dtU(b) = dtU(b) / dmag

                    oldVal = interp1DClamped(mixingPlanes(idx)%nUpValid, mixingPlanes(idx)%rUp, mixingPlanes(idx)%nuUp, rU(b))
                    nuU(b) = (one - rel) * oldVal + rel * nuU(b)
                end do
            end if
            if (mixingPlanes(idx)%nDownValid > 0) then
                do b = 1, nDn
                    oldVal = interp1DClamped(mixingPlanes(idx)%nDownValid, mixingPlanes(idx)%rDown, &
                                             mixingPlanes(idx)%psDown, rD(b))
                    psD(b) = (one - rel) * oldVal + rel * psD(b)
                end do
            end if
        end if

        ! Cache profiles
        if (allocated(mixingPlanes(idx)%rUp)) deallocate (mixingPlanes(idx)%rUp)
        if (allocated(mixingPlanes(idx)%ptUp)) deallocate (mixingPlanes(idx)%ptUp)
        if (allocated(mixingPlanes(idx)%ttUp)) deallocate (mixingPlanes(idx)%ttUp)
        if (allocated(mixingPlanes(idx)%daUp)) deallocate (mixingPlanes(idx)%daUp)
        if (allocated(mixingPlanes(idx)%drUp)) deallocate (mixingPlanes(idx)%drUp)
        if (allocated(mixingPlanes(idx)%dtUp)) deallocate (mixingPlanes(idx)%dtUp)
        if (allocated(mixingPlanes(idx)%nuUp)) deallocate (mixingPlanes(idx)%nuUp)
        if (allocated(mixingPlanes(idx)%rDown)) deallocate (mixingPlanes(idx)%rDown)
        if (allocated(mixingPlanes(idx)%psDown)) deallocate (mixingPlanes(idx)%psDown)

        allocate (mixingPlanes(idx)%rUp(nUp), mixingPlanes(idx)%ptUp(nUp), &
                  mixingPlanes(idx)%ttUp(nUp), mixingPlanes(idx)%daUp(nUp), &
                  mixingPlanes(idx)%drUp(nUp), mixingPlanes(idx)%dtUp(nUp), &
                  mixingPlanes(idx)%nuUp(nUp))
        allocate (mixingPlanes(idx)%rDown(nDn), mixingPlanes(idx)%psDown(nDn))

        mixingPlanes(idx)%nUpValid = nUp
        mixingPlanes(idx)%rUp = rU
        mixingPlanes(idx)%ptUp = ptU
        mixingPlanes(idx)%ttUp = ttU
        mixingPlanes(idx)%daUp = daU
        mixingPlanes(idx)%drUp = drU
        mixingPlanes(idx)%dtUp = dtU
        mixingPlanes(idx)%nuUp = nuU

        mixingPlanes(idx)%nDownValid = nDn
        mixingPlanes(idx)%rDown = rD
        mixingPlanes(idx)%psDown = psD
        mixingPlanes(idx)%initialized = .true.

        ! Apply upstream mixed-out total state -> downstream inlet
        call applyProfileInlet(mixingPlanes(idx)%downFamID, &
                               mixingPlanes(idx)%axis, &
                               mixingPlanes(idx)%origin, &
                               nUp, rU, ptU, ttU, daU, drU, dtU, nuU, &
                               mixingPlanes(idx)%turbTransfer)

        ! Apply downstream mixed-out static pressure -> upstream outlet
        call applyProfileOutflowPressure(mixingPlanes(idx)%upFamID, &
                                         mixingPlanes(idx)%axis, &
                                         mixingPlanes(idx)%origin, &
                                         nDn, rD, psD)

        deallocate (tblUp, tblDn, rU, ptU, ttU, daU, drU, dtU, nuU, rD, psD)
    end subroutine updateSingleMixingPlane

end module turboBC
