module turboBC_ad
    !
    ! Pure-functional steady-state evaluation (relax = 1.0, non-mutating) and
    ! exact discrete forward (tangent, _d) and reverse (adjoint, _b)
    ! differentiation of all turbomachinery boundary conditions:
    !   1. Radial-profile subsonic inlets (radialInlets)
    !   2. Radial-equilibrium static-pressure outflows (radEqOutflows, incl. pMidSId)
    !   3. Bidirectional constant-area mixed-out mixing planes (mixingPlanes)
    !
    use constants
    implicit none

contains

    ! =========================================================================
    ! Pure-Functional Steady-State TurboBC Evaluation (for master / FD)
    ! =========================================================================

    subroutine updateTurboBCs_steady(level)
        !
        ! Evaluate the exact steady-state (relax = 1.0) turbomachinery BCs on
        ! grid level without mutating primal relaxation caches.
        !
        use turboBCData, only: nRadialInlets, nRadEqOutflows, nMixingPlanes, &
                               radialInlets, radEqOutflows, mixingPlanes
        implicit none
        integer(kind=intType), intent(in) :: level
        integer(kind=intType) :: idx

        do idx = 1, nRadialInlets
            if (radialInlets(idx)%active) call applySingleRadialInlet_lvl(idx, level)
        end do
        do idx = 1, nRadEqOutflows
            if (radEqOutflows(idx)%active) call evalSingleRadEq_steady(idx, level)
        end do
        do idx = 1, nMixingPlanes
            if (mixingPlanes(idx)%active) call evalSingleMixingPlane_steady(idx, level)
        end do
    end subroutine updateTurboBCs_steady

    subroutine applySingleRadialInlet_lvl(idx, level)
        use turboBCData, only: radialInlets
        use turboBC, only: getFaceCenterAndInterior, getCylBasis, interp1DClamped
        use block, only: flowDoms, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, TRef, HRef, muRef, rhoRef, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: idx, level
        integer(kind=intType) :: sps, nn, mm, i, j, ii, jj, kk
        integer(kind=intType) :: iBeg, iEnd, jBeg, jEnd, fid, nPts
        real(kind=realType) :: xc(3), dADum, r, ea(3), er(3), et(3)
        real(kind=realType) :: ptSI, ttSI, alphaR, phiR, nuSI, htSI, nuRef
        real(kind=realType) :: da, dr, dt, dir(3), dmag, cpDim

        fid = radialInlets(idx)%famID
        nPts = radialInlets(idx)%nPts
        nuRef = muRef / max(rhoRef, eps)
        cpDim = gammaConstant * RGasDim / (gammaConstant - one)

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
                            call getCylBasis(xc, radialInlets(idx)%axis, radialInlets(idx)%origin, r, ea, er, et)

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
    end subroutine applySingleRadialInlet_lvl

    subroutine applyProfileOutflowPressure_lvl(fid, level, axis, origin, nPts, rProf, pProfSI)
        use turboBC, only: getFaceCenterAndInterior, getCylBasis, interp1DClamped
        use block, only: flowDoms, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef
        implicit none

        integer(kind=intType), intent(in) :: fid, level, nPts
        real(kind=realType), intent(in) :: axis(3), origin(3), rProf(nPts), pProfSI(nPts)

        integer(kind=intType) :: sps, nn, mm, i, j, ii, jj, kk, iBeg, iEnd, jBeg, jEnd
        real(kind=realType) :: xc(3), dADum, r, ea(3), er(3), et(3), pSI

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
    end subroutine applyProfileOutflowPressure_lvl

    subroutine applyProfileInlet_lvl(fid, level, axis, origin, nPts, rProf, ptProf, ttProf, &
                                     daProf, drProf, dtProf, nuProf, turbTransfer)
        use turboBC, only: getFaceCenterAndInterior, getCylBasis, interp1DClamped
        use block, only: flowDoms, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, TRef, HRef, muRef, rhoRef, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: fid, level, nPts
        real(kind=realType), intent(in) :: axis(3), origin(3)
        real(kind=realType), intent(in) :: rProf(nPts), ptProf(nPts), ttProf(nPts)
        real(kind=realType), intent(in) :: daProf(nPts), drProf(nPts), dtProf(nPts), nuProf(nPts)
        logical, intent(in) :: turbTransfer

        integer(kind=intType) :: sps, nn, mm, i, j, ii, jj, kk, iBeg, iEnd, jBeg, jEnd
        real(kind=realType) :: xc(3), dADum, r, ea(3), er(3), et(3)
        real(kind=realType) :: ptSI, ttSI, da, dr, dt, nuSI, dir(3), dmag, htSI, cpDim, nuRef, nDotD

        cpDim = gammaConstant * RGasDim / (gammaConstant - one)
        nuRef = muRef / max(rhoRef, eps)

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
                            da = max(interp1DClamped(nPts, rProf, daProf, r), 0.1_realType)
                            dr = interp1DClamped(nPts, rProf, drProf, r)
                            dt = interp1DClamped(nPts, rProf, dtProf, r)
                            nuSI = interp1DClamped(nPts, rProf, nuProf, r)

                            dir = da * ea + dr * er + dt * et
                            dmag = sqrt(max(eps, sum(dir**2)))
                            dir = dir / dmag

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
    end subroutine applyProfileInlet_lvl

    subroutine evalSingleRadEq_steady(idx, level)
        use turboBCData, only: radEqOutflows
        use turboBC, only: computePlaneMixedOut, interp1DClamped
        implicit none
        integer(kind=intType), intent(in) :: idx, level

        integer(kind=intType) :: nB, nValid, nSlicesFam, b, iMid
        real(kind=realType), allocatable :: tbl(:, :), rNew(:), pNew(:)
        real(kind=realType) :: mdotP, omegaAx, rMid, sMid, dr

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
            pNew(iMid) = radEqOutflows(idx)%pMidSI - half * (tbl(16, iMid) + sMid) * (rMid - rNew(iMid))
            pNew(iMid + 1) = radEqOutflows(idx)%pMidSI + half * (sMid + tbl(16, iMid + 1)) * (rNew(iMid + 1) - rMid)
            do b = iMid + 2, nValid
                dr = rNew(b) - rNew(b - 1)
                pNew(b) = pNew(b - 1) + half * (tbl(16, b - 1) + tbl(16, b)) * dr
            end do
            do b = iMid - 1, 1, -1
                dr = rNew(b + 1) - rNew(b)
                pNew(b) = pNew(b + 1) - half * (tbl(16, b) + tbl(16, b + 1)) * dr
            end do
        end if

        do b = 1, nValid
            pNew(b) = max(pNew(b), 0.2_realType * radEqOutflows(idx)%pMidSI)
        end do

        call applyProfileOutflowPressure_lvl(radEqOutflows(idx)%famID, level, &
                                             radEqOutflows(idx)%axis, radEqOutflows(idx)%origin, &
                                             nValid, rNew, pNew)
        deallocate (tbl, rNew, pNew)
    end subroutine evalSingleRadEq_steady

    subroutine evalSingleMixingPlane_steady(idx, level)
        use turboBCData, only: mixingPlanes
        use turboBC, only: computePlaneMixedOut
        implicit none
        integer(kind=intType), intent(in) :: idx, level

        integer(kind=intType) :: nB, nUp, nDn, nSlUp, nSlDn, b
        real(kind=realType), allocatable :: tblUp(:, :), tblDn(:, :)
        real(kind=realType), allocatable :: rU(:), ptU(:), ttU(:), daU(:), drU(:), dtU(:), nuU(:)
        real(kind=realType), allocatable :: rD(:), psD(:)
        real(kind=realType) :: mdotUpP, mdotDnP, omUp, omDn, vmag, dmag

        nB = mixingPlanes(idx)%nBands
        allocate (tblUp(16, nB), tblDn(16, nB))
        call computePlaneMixedOut(mixingPlanes(idx)%upFamID, level, nB, &
                                  mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                  mixingPlanes(idx)%machLimit, tblUp, nUp, mdotUpP, nSlUp, omUp)
        call computePlaneMixedOut(mixingPlanes(idx)%downFamID, level, nB, &
                                  mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                  mixingPlanes(idx)%machLimit, tblDn, nDn, mdotDnP, nSlDn, omDn)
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

        call applyProfileInlet_lvl(mixingPlanes(idx)%downFamID, level, &
                                   mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                   nUp, rU, ptU, ttU, daU, drU, dtU, nuU, &
                                   mixingPlanes(idx)%turbTransfer)
        call applyProfileOutflowPressure_lvl(mixingPlanes(idx)%upFamID, level, &
                                             mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                             nDn, rD, psD)
        deallocate (tblUp, tblDn, rU, ptU, ttU, daU, drU, dtU, nuU, rD, psD)
    end subroutine evalSingleMixingPlane_steady

#ifndef USE_COMPLEX

    ! =========================================================================
    ! Low-Level Geometric & Interpolation AD Helpers
    ! =========================================================================

    subroutine getCylBasis_d(pt, ptd, axis, origin, r, rd, ea, er, erd, et, etd)
        implicit none
        real(kind=realType), intent(in) :: pt(3), ptd(3), axis(3), origin(3)
        real(kind=realType), intent(out) :: r, rd, ea(3), er(3), erd(3), et(3), etd(3)
        real(kind=realType) :: rel(3), reld(3), xa, xad, rvec(3), rvecd(3)

        ea = axis
        rel = pt - origin; reld = ptd
        xa = dot_product(rel, ea); xad = dot_product(reld, ea)
        rvec = rel - xa * ea; rvecd = reld - xad * ea
        r = sqrt(sum(rvec**2))
        if (r > 1.0e-14_realType) then
            rd = dot_product(rvec, rvecd) / r
            er = rvec / r
            erd = (rvecd - er * rd) / r
        else
            rd = zero
            if (abs(ea(1)) < 0.9_realType) then
                er = (/one, zero, zero/) - ea(1) * ea
            else
                er = (/zero, one, zero/) - ea(2) * ea
            end if
            er = er / sqrt(max(eps, sum(er**2)))
            erd = zero
        end if
        et(1) = ea(2) * er(3) - ea(3) * er(2)
        et(2) = ea(3) * er(1) - ea(1) * er(3)
        et(3) = ea(1) * er(2) - ea(2) * er(1)
        etd(1) = ea(2) * erd(3) - ea(3) * erd(2)
        etd(2) = ea(3) * erd(1) - ea(1) * erd(3)
        etd(3) = ea(1) * erd(2) - ea(2) * erd(1)
    end subroutine getCylBasis_d

    subroutine getCylBasis_b(pt, ptb, axis, origin, rb, erb_in, etb_in)
        implicit none
        real(kind=realType), intent(in) :: pt(3), axis(3), origin(3), rb, erb_in(3), etb_in(3)
        real(kind=realType), intent(inout) :: ptb(3)
        real(kind=realType) :: ea(3), rel(3), xa, rvec(3), r, er(3)
        real(kind=realType) :: erb(3), rvecb(3), xab

        ea = axis
        rel = pt - origin
        xa = dot_product(rel, ea)
        rvec = rel - xa * ea
        r = sqrt(sum(rvec**2))
        if (r <= 1.0e-14_realType) return
        er = rvec / r

        erb = erb_in
        erb(1) = erb(1) + ea(3) * etb_in(2) - ea(2) * etb_in(3)
        erb(2) = erb(2) + ea(1) * etb_in(3) - ea(3) * etb_in(1)
        erb(3) = erb(3) + ea(2) * etb_in(1) - ea(1) * etb_in(2)

        rvecb = (erb - dot_product(er, erb) * er) / r + rb * er
        xab = -dot_product(ea, rvecb)
        ptb = ptb + rvecb + xab * ea
    end subroutine getCylBasis_b

    subroutine getFaceCenterAndInterior_d(blk, level, sps, mm, i, j, xc, xcd, dA, dAd, ii, jj, kk)
        use block, only: flowDoms, flowDomsd
        implicit none
        integer(kind=intType), intent(in) :: blk, level, sps, mm, i, j
        real(kind=realType), intent(out) :: xc(3), xcd(3), dA, dAd
        integer(kind=intType), intent(out) :: ii, jj, kk

        integer(kind=intType) :: faceID, il, jl, kl, iN0, iN1, jN0, jN1
        real(kind=realType) :: sVec(3), sVecd(3)

        faceID = flowDoms(blk, level, sps)%BCFaceID(mm)
        il = flowDoms(blk, level, sps)%il
        jl = flowDoms(blk, level, sps)%jl
        kl = flowDoms(blk, level, sps)%kl

        select case (faceID)
        case (iMin)
            iN0 = max(1_intType, min(jl - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(1, iN0, jN0, 1:3) + flowDoms(blk, level, sps)%x(1, iN1, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(1, iN0, jN1, 1:3) + flowDoms(blk, level, sps)%x(1, iN1, jN1, 1:3))
            xcd = fourth * (flowDomsd(blk, level, sps)%x(1, iN0, jN0, 1:3) + flowDomsd(blk, level, sps)%x(1, iN1, jN0, 1:3) + &
                            flowDomsd(blk, level, sps)%x(1, iN0, jN1, 1:3) + flowDomsd(blk, level, sps)%x(1, iN1, jN1, 1:3))
            ii = 2; jj = max(2_intType, min(jl, i)); kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%si(1, jj, kk, 1:3)
            sVecd = flowDomsd(blk, level, sps)%si(1, jj, kk, 1:3)
        case (iMax)
            iN0 = max(1_intType, min(jl - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(il, iN0, jN0, 1:3) + flowDoms(blk, level, sps)%x(il, iN1, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(il, iN0, jN1, 1:3) + flowDoms(blk, level, sps)%x(il, iN1, jN1, 1:3))
            xcd = fourth * (flowDomsd(blk, level, sps)%x(il, iN0, jN0, 1:3) + flowDomsd(blk, level, sps)%x(il, iN1, jN0, 1:3) + &
                            flowDomsd(blk, level, sps)%x(il, iN0, jN1, 1:3) + flowDomsd(blk, level, sps)%x(il, iN1, jN1, 1:3))
            ii = il; jj = max(2_intType, min(jl, i)); kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%si(il, jj, kk, 1:3)
            sVecd = flowDomsd(blk, level, sps)%si(il, jj, kk, 1:3)
        case (jMin)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(iN0, 1, jN0, 1:3) + flowDoms(blk, level, sps)%x(iN1, 1, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN0, 1, jN1, 1:3) + flowDoms(blk, level, sps)%x(iN1, 1, jN1, 1:3))
            xcd = fourth * (flowDomsd(blk, level, sps)%x(iN0, 1, jN0, 1:3) + flowDomsd(blk, level, sps)%x(iN1, 1, jN0, 1:3) + &
                            flowDomsd(blk, level, sps)%x(iN0, 1, jN1, 1:3) + flowDomsd(blk, level, sps)%x(iN1, 1, jN1, 1:3))
            ii = max(2_intType, min(il, i)); jj = 2; kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%sj(ii, 1, kk, 1:3)
            sVecd = flowDomsd(blk, level, sps)%sj(ii, 1, kk, 1:3)
        case (jMax)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(iN0, jl, jN0, 1:3) + flowDoms(blk, level, sps)%x(iN1, jl, jN0, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN0, jl, jN1, 1:3) + flowDoms(blk, level, sps)%x(iN1, jl, jN1, 1:3))
            xcd = fourth * (flowDomsd(blk, level, sps)%x(iN0, jl, jN0, 1:3) + flowDomsd(blk, level, sps)%x(iN1, jl, jN0, 1:3) + &
                            flowDomsd(blk, level, sps)%x(iN0, jl, jN1, 1:3) + flowDomsd(blk, level, sps)%x(iN1, jl, jN1, 1:3))
            ii = max(2_intType, min(il, i)); jj = jl; kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%sj(ii, jl, kk, 1:3)
            sVecd = flowDomsd(blk, level, sps)%sj(ii, jl, kk, 1:3)
        case (kMin)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(jl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(iN0, jN0, 1, 1:3) + flowDoms(blk, level, sps)%x(iN1, jN0, 1, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN0, jN1, 1, 1:3) + flowDoms(blk, level, sps)%x(iN1, jN1, 1, 1:3))
            xcd = fourth * (flowDomsd(blk, level, sps)%x(iN0, jN0, 1, 1:3) + flowDomsd(blk, level, sps)%x(iN1, jN0, 1, 1:3) + &
                            flowDomsd(blk, level, sps)%x(iN0, jN1, 1, 1:3) + flowDomsd(blk, level, sps)%x(iN1, jN1, 1, 1:3))
            ii = max(2_intType, min(il, i)); jj = max(2_intType, min(jl, j)); kk = 2
            sVec = flowDoms(blk, level, sps)%sk(ii, jj, 1, 1:3)
            sVecd = flowDomsd(blk, level, sps)%sk(ii, jj, 1, 1:3)
        case (kMax)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(jl - 1, j - 1)); jN1 = jN0 + 1
            xc = fourth * (flowDoms(blk, level, sps)%x(iN0, jN0, kl, 1:3) + flowDoms(blk, level, sps)%x(iN1, jN0, kl, 1:3) + &
                           flowDoms(blk, level, sps)%x(iN0, jN1, kl, 1:3) + flowDoms(blk, level, sps)%x(iN1, jN1, kl, 1:3))
            xcd = fourth * (flowDomsd(blk, level, sps)%x(iN0, jN0, kl, 1:3) + flowDomsd(blk, level, sps)%x(iN1, jN0, kl, 1:3) + &
                            flowDomsd(blk, level, sps)%x(iN0, jN1, kl, 1:3) + flowDomsd(blk, level, sps)%x(iN1, jN1, kl, 1:3))
            ii = max(2_intType, min(il, i)); jj = max(2_intType, min(jl, j)); kk = kl
            sVec = flowDoms(blk, level, sps)%sk(ii, jj, kl, 1:3)
            sVecd = flowDomsd(blk, level, sps)%sk(ii, jj, kl, 1:3)
        case default
            xc = zero; xcd = zero; sVec = zero; sVecd = zero; ii = 2; jj = 2; kk = 2
        end select

        dA = sqrt(sum(sVec**2))
        if (dA > 1.0e-30_realType) then
            dAd = dot_product(sVec, sVecd) / dA
        else
            dAd = zero
        end if
    end subroutine getFaceCenterAndInterior_d

    subroutine getFaceCenterAndInterior_b(blk, level, sps, mm, i, j, xcb, dAb)
        use block, only: flowDoms, flowDomsd
        implicit none
        integer(kind=intType), intent(in) :: blk, level, sps, mm, i, j
        real(kind=realType), intent(in) :: xcb(3), dAb

        integer(kind=intType) :: faceID, il, jl, kl, iN0, iN1, jN0, jN1, ii, jj, kk
        real(kind=realType) :: sVec(3), dA, sVecb(3)

        faceID = flowDoms(blk, level, sps)%BCFaceID(mm)
        il = flowDoms(blk, level, sps)%il
        jl = flowDoms(blk, level, sps)%jl
        kl = flowDoms(blk, level, sps)%kl

        select case (faceID)
        case (iMin)
            iN0 = max(1_intType, min(jl - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            flowDomsd(blk, level, sps)%x(1, iN0, jN0, 1:3) = flowDomsd(blk, level, sps)%x(1, iN0, jN0, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(1, iN1, jN0, 1:3) = flowDomsd(blk, level, sps)%x(1, iN1, jN0, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(1, iN0, jN1, 1:3) = flowDomsd(blk, level, sps)%x(1, iN0, jN1, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(1, iN1, jN1, 1:3) = flowDomsd(blk, level, sps)%x(1, iN1, jN1, 1:3) + fourth * xcb
            jj = max(2_intType, min(jl, i)); kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%si(1, jj, kk, 1:3)
            dA = sqrt(sum(sVec**2))
            if (dA > 1.0e-30_realType) then
                sVecb = (dAb / dA) * sVec
                flowDomsd(blk, level, sps)%si(1, jj, kk, 1:3) = flowDomsd(blk, level, sps)%si(1, jj, kk, 1:3) + sVecb
            end if
        case (iMax)
            iN0 = max(1_intType, min(jl - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            flowDomsd(blk, level, sps)%x(il, iN0, jN0, 1:3) = flowDomsd(blk, level, sps)%x(il, iN0, jN0, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(il, iN1, jN0, 1:3) = flowDomsd(blk, level, sps)%x(il, iN1, jN0, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(il, iN0, jN1, 1:3) = flowDomsd(blk, level, sps)%x(il, iN0, jN1, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(il, iN1, jN1, 1:3) = flowDomsd(blk, level, sps)%x(il, iN1, jN1, 1:3) + fourth * xcb
            jj = max(2_intType, min(jl, i)); kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%si(il, jj, kk, 1:3)
            dA = sqrt(sum(sVec**2))
            if (dA > 1.0e-30_realType) then
                sVecb = (dAb / dA) * sVec
                flowDomsd(blk, level, sps)%si(il, jj, kk, 1:3) = flowDomsd(blk, level, sps)%si(il, jj, kk, 1:3) + sVecb
            end if
        case (jMin)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            flowDomsd(blk, level, sps)%x(iN0, 1, jN0, 1:3) = flowDomsd(blk, level, sps)%x(iN0, 1, jN0, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN1, 1, jN0, 1:3) = flowDomsd(blk, level, sps)%x(iN1, 1, jN0, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN0, 1, jN1, 1:3) = flowDomsd(blk, level, sps)%x(iN0, 1, jN1, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN1, 1, jN1, 1:3) = flowDomsd(blk, level, sps)%x(iN1, 1, jN1, 1:3) + fourth * xcb
            ii = max(2_intType, min(il, i)); kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%sj(ii, 1, kk, 1:3)
            dA = sqrt(sum(sVec**2))
            if (dA > 1.0e-30_realType) then
                sVecb = (dAb / dA) * sVec
                flowDomsd(blk, level, sps)%sj(ii, 1, kk, 1:3) = flowDomsd(blk, level, sps)%sj(ii, 1, kk, 1:3) + sVecb
            end if
        case (jMax)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(kl - 1, j - 1)); jN1 = jN0 + 1
            flowDomsd(blk, level, sps)%x(iN0, jl, jN0, 1:3) = flowDomsd(blk, level, sps)%x(iN0, jl, jN0, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN1, jl, jN0, 1:3) = flowDomsd(blk, level, sps)%x(iN1, jl, jN0, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN0, jl, jN1, 1:3) = flowDomsd(blk, level, sps)%x(iN0, jl, jN1, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN1, jl, jN1, 1:3) = flowDomsd(blk, level, sps)%x(iN1, jl, jN1, 1:3) + fourth * xcb
            ii = max(2_intType, min(il, i)); kk = max(2_intType, min(kl, j))
            sVec = flowDoms(blk, level, sps)%sj(ii, jl, kk, 1:3)
            dA = sqrt(sum(sVec**2))
            if (dA > 1.0e-30_realType) then
                sVecb = (dAb / dA) * sVec
                flowDomsd(blk, level, sps)%sj(ii, jl, kk, 1:3) = flowDomsd(blk, level, sps)%sj(ii, jl, kk, 1:3) + sVecb
            end if
        case (kMin)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(jl - 1, j - 1)); jN1 = jN0 + 1
            flowDomsd(blk, level, sps)%x(iN0, jN0, 1, 1:3) = flowDomsd(blk, level, sps)%x(iN0, jN0, 1, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN1, jN0, 1, 1:3) = flowDomsd(blk, level, sps)%x(iN1, jN0, 1, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN0, jN1, 1, 1:3) = flowDomsd(blk, level, sps)%x(iN0, jN1, 1, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN1, jN1, 1, 1:3) = flowDomsd(blk, level, sps)%x(iN1, jN1, 1, 1:3) + fourth * xcb
            ii = max(2_intType, min(il, i)); jj = max(2_intType, min(jl, j))
            sVec = flowDoms(blk, level, sps)%sk(ii, jj, 1, 1:3)
            dA = sqrt(sum(sVec**2))
            if (dA > 1.0e-30_realType) then
                sVecb = (dAb / dA) * sVec
                flowDomsd(blk, level, sps)%sk(ii, jj, 1, 1:3) = flowDomsd(blk, level, sps)%sk(ii, jj, 1, 1:3) + sVecb
            end if
        case (kMax)
            iN0 = max(1_intType, min(il - 1, i - 1)); iN1 = iN0 + 1
            jN0 = max(1_intType, min(jl - 1, j - 1)); jN1 = jN0 + 1
            flowDomsd(blk, level, sps)%x(iN0, jN0, kl, 1:3) = flowDomsd(blk, level, sps)%x(iN0, jN0, kl, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN1, jN0, kl, 1:3) = flowDomsd(blk, level, sps)%x(iN1, jN0, kl, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN0, jN1, kl, 1:3) = flowDomsd(blk, level, sps)%x(iN0, jN1, kl, 1:3) + fourth * xcb
            flowDomsd(blk, level, sps)%x(iN1, jN1, kl, 1:3) = flowDomsd(blk, level, sps)%x(iN1, jN1, kl, 1:3) + fourth * xcb
            ii = max(2_intType, min(il, i)); jj = max(2_intType, min(jl, j))
            sVec = flowDoms(blk, level, sps)%sk(ii, jj, kl, 1:3)
            dA = sqrt(sum(sVec**2))
            if (dA > 1.0e-30_realType) then
                sVecb = (dAb / dA) * sVec
                flowDomsd(blk, level, sps)%sk(ii, jj, kl, 1:3) = flowDomsd(blk, level, sps)%sk(ii, jj, kl, 1:3) + sVecb
            end if
        end select
    end subroutine getFaceCenterAndInterior_b

    subroutine interp1DClamped_d(n, xTab, xTabd, yTab, yTabd, xq, xqd, yq, yqd)
        implicit none
        integer(kind=intType), intent(in) :: n
        real(kind=realType), intent(in) :: xTab(n), xTabd(n), yTab(n), yTabd(n), xq, xqd
        real(kind=realType), intent(out) :: yq, yqd

        integer(kind=intType) :: lo, hi, mid
        real(kind=realType) :: dx, t, td

        if (n <= 1 .or. xq <= xTab(1)) then
            yq = yTab(1); yqd = yTabd(1); return
        end if
        if (xq >= xTab(n)) then
            yq = yTab(n); yqd = yTabd(n); return
        end if

        lo = 1; hi = n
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
            td = (xqd - xTabd(lo) - t * (xTabd(hi) - xTabd(lo))) / dx
            yq = (one - t) * yTab(lo) + t * yTab(hi)
            yqd = (one - t) * yTabd(lo) + t * yTabd(hi) + (yTab(hi) - yTab(lo)) * td
        else
            yq = half * (yTab(lo) + yTab(hi))
            yqd = half * (yTabd(lo) + yTabd(hi))
        end if
    end subroutine interp1DClamped_d

    subroutine interp1DClamped_b(n, xTab, xTabb, yTab, yTabb, xq, xqb, yqb)
        implicit none
        integer(kind=intType), intent(in) :: n
        real(kind=realType), intent(in) :: xTab(n), yTab(n), xq, yqb
        real(kind=realType), intent(inout) :: xTabb(n), yTabb(n), xqb

        integer(kind=intType) :: lo, hi, mid
        real(kind=realType) :: dx, t, tb, invDx

        if (n <= 1 .or. xq <= xTab(1)) then
            yTabb(1) = yTabb(1) + yqb; return
        end if
        if (xq >= xTab(n)) then
            yTabb(n) = yTabb(n) + yqb; return
        end if

        lo = 1; hi = n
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
            invDx = one / dx
            t = (xq - xTab(lo)) * invDx
            yTabb(lo) = yTabb(lo) + (one - t) * yqb
            yTabb(hi) = yTabb(hi) + t * yqb
            tb = (yTab(hi) - yTab(lo)) * yqb
            xqb = xqb + tb * invDx
            xTabb(lo) = xTabb(lo) - (one - t) * tb * invDx
            xTabb(hi) = xTabb(hi) - t * tb * invDx
        else
            yTabb(lo) = yTabb(lo) + half * yqb
            yTabb(hi) = yTabb(hi) + half * yqb
        end if
    end subroutine interp1DClamped_b

    ! =========================================================================
    ! Band-Layer Discovery Helper (Shared by Mixed-Out _d and _b)
    ! =========================================================================

    subroutine discoverRadialLayers(fid, level, axis, origin, rLayer, nLayers)
        use turboBC, only: getFaceCenterAndInterior, getCylBasis, getFaceRadialBounds
        use block, only: flowDoms, nDom
        use communication, only: adflow_comm_world, nProc
        implicit none

        integer(kind=intType), intent(in) :: fid, level
        real(kind=realType), intent(in) :: axis(3), origin(3)
        real(kind=realType), allocatable, intent(out) :: rLayer(:)
        integer(kind=intType), intent(out) :: nLayers

        integer :: ierr
        integer, allocatable :: cntsU(:), dplsU(:)
        integer(kind=intType) :: nn, mm, i, j, ii, jj, kk, i0, i1, j0, j1, p
        integer(kind=intType) :: nLocU, capU, nGlobU, kIdx, nInClust
        real(kind=realType) :: rMinLoc, rMaxLoc, rMin, rMax, rMinF, rMaxF, drF, rTol
        real(kind=realType) :: xc(3), r, ea(3), er(3), et(3), dA, keyR, keyDr, sumR, minDr
        real(kind=realType), allocatable :: locR(:), locDr(:), globR(:), globDr(:), tmpArr(:)
        logical :: foundU

        nLayers = 0
        rMinLoc = 1.0e30_realType
        rMaxLoc = -1.0e30_realType
        capU = 128
        nLocU = 0
        allocate (locR(capU), locDr(capU))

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
                                allocate (tmpArr(2 * capU)); tmpArr(1:capU) = locR(1:capU); call move_alloc(tmpArr, locR)
                                allocate (tmpArr(2 * capU)); tmpArr(1:capU) = locDr(1:capU); call move_alloc(tmpArr, locDr)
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
        if (rMax <= rMin) then
            deallocate (locR, locDr)
            allocate (rLayer(1)); rLayer = zero
            return
        end if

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
        if (nGlobU > 0) then
            sumR = globR(1); minDr = globDr(1); nInClust = 1
            do i = 2, nGlobU
                rTol = max(0.35_realType * min(minDr, globDr(i)), 1.0e-6_realType * (rMax - rMin))
                if (globR(i) - (sumR / real(nInClust, realType)) <= rTol) then
                    sumR = sumR + globR(i)
                    minDr = min(minDr, globDr(i))
                    nInClust = nInClust + 1
                else
                    nLayers = nLayers + 1
                    rLayer(nLayers) = sumR / real(nInClust, realType)
                    sumR = globR(i); minDr = globDr(i); nInClust = 1
                end if
            end do
            nLayers = nLayers + 1
            rLayer(nLayers) = sumR / real(nInClust, realType)
        end if

        deallocate (locR, locDr, cntsU, dplsU, globR, globDr)
    end subroutine discoverRadialLayers

    integer(kind=intType) function findBandForRadius(r, nLayers, rLayer, nBands) result(b)
        implicit none
        real(kind=realType), intent(in) :: r, rLayer(:)
        integer(kind=intType), intent(in) :: nLayers, nBands
        integer(kind=intType) :: kIdx, lo, hi, mid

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
    end function findBandForRadius

    ! =========================================================================
    ! Constant-Area Mixed-Out Plane Integration AD (Forward & Reverse)
    ! =========================================================================

    subroutine computePlaneMixedOut_d(fid, level, nBands, axis, origin, machLimit, &
                                      outTable, outTabled, nValid)
        use block, only: flowDoms, flowDomsd, nDom
        use communication, only: adflow_comm_world
        use flowVarRefState, only: pRef, pRefd, rhoRef, rhoRefd, muRef, muRefd, uRef, uRefd, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: fid, level, nBands
        real(kind=realType), intent(in) :: axis(3), origin(3), machLimit
        real(kind=realType), intent(out) :: outTable(16, nBands), outTabled(16, nBands)
        integer(kind=intType), intent(out) :: nValid

        integer :: ierr
        integer(kind=intType) :: nn, mm, i, j, ii, jj, kk, b, i0, i1, j0, j1, nLayers
        real(kind=realType), allocatable :: rLayer(:)
        real(kind=realType) :: xc(3), xcd(3), r, rd, ea(3), er(3), erd(3), et(3), etd(3), dA, dAd
        real(kind=realType) :: rho, rhod, pSI, pSId, u(3), ud(3), va, vad, vr, vrd, vt, vtd, v2, v2d
        real(kind=realType) :: ts, tsd, tsDen, tsDend, ht, htd, nuSI, nuSId, nuRef, nuRefd, cpDim, gam, gm1, govgm1
        real(kind=realType) :: m2, m2d, mDen, mDend, fac, facd, ptLoc, ptLocd, ttLoc, ttLocd, dm, dmd
        real(kind=realType) :: rSafe, rSafed, swirlLoc, swirlLocd
        real(kind=realType) :: locSums(14, nBands), globSums(14, nBands)
        real(kind=realType) :: locSumsd(14, nBands), globSumsd(14, nBands)
        real(kind=realType) :: Ab, Abd, Rb, Rbd, Fm, Fmd, Fma, Fmad, Fmr, Fmrd, Fmt, Fmtd, Fe, Fed, Fnu, Fnud
        real(kind=realType) :: fm_a, fm_ad, fa_a, fa_ad, fr_a, fr_ad, ft_a, ft_ad, fe_a, fe_ad
        real(kind=realType) :: vrb, vrbd, vtb, vtbd, htb, htbd, vab, vabd, rhob, rhobd, pb, pbd
        real(kind=realType) :: tsb, tsbd, ttb, ttbd, ptb, ptbd, nub, nubd, asnd, Bq, Bqd, Cq, Cqd, disc, discd, sqD, sqDd
        real(kind=realType) :: vtot2, vtot2d, ttA, ttAd, ttFloor, ttFloord, ptA, ptAd
        logical :: useMixed

        outTable = zero; outTabled = zero; nValid = 0
        gam = gammaConstant; gm1 = gam - one; govgm1 = gam / gm1
        cpDim = gam * RGasDim / gm1
        if (rhoRef > eps) then
            nuRef = muRef / rhoRef
            nuRefd = (muRefd * rhoRef - muRef * rhoRefd) / (rhoRef * rhoRef)
        else
            nuRef = muRef / eps
            nuRefd = muRefd / eps
        end if

        call discoverRadialLayers(fid, level, axis, origin, rLayer, nLayers)
        if (nLayers < 1) then
            deallocate (rLayer)
            return
        end if

        locSums = zero; locSumsd = zero
        do nn = 1, nDom
            do mm = 1, flowDoms(nn, level, 1)%nBocos
                if (flowDoms(nn, level, 1)%BCData(mm)%famID /= fid) cycle
                i0 = flowDoms(nn, level, 1)%BCData(mm)%inBeg + 1
                i1 = flowDoms(nn, level, 1)%BCData(mm)%inEnd
                j0 = flowDoms(nn, level, 1)%BCData(mm)%jnBeg + 1
                j1 = flowDoms(nn, level, 1)%BCData(mm)%jnEnd
                do j = j0, j1
                    do i = i0, i1
                        call getFaceCenterAndInterior_d(nn, level, 1_intType, mm, i, j, xc, xcd, dA, dAd, ii, jj, kk)
                        call getCylBasis_d(xc, xcd, axis, origin, r, rd, ea, er, erd, et, etd)
                        b = findBandForRadius(r, nLayers, rLayer, nBands)
                        if (dA <= 1.0e-30_realType) cycle

                        rho = flowDoms(nn, level, 1)%w(ii, jj, kk, irho) * rhoRef
                        rhod = flowDomsd(nn, level, 1)%w(ii, jj, kk, irho) * rhoRef + &
                               flowDoms(nn, level, 1)%w(ii, jj, kk, irho) * rhoRefd
                        pSI = flowDoms(nn, level, 1)%p(ii, jj, kk) * pRef
                        pSId = flowDomsd(nn, level, 1)%p(ii, jj, kk) * pRef + &
                               flowDoms(nn, level, 1)%p(ii, jj, kk) * pRefd
                        u(1) = flowDoms(nn, level, 1)%w(ii, jj, kk, ivx) * uRef
                        ud(1) = flowDomsd(nn, level, 1)%w(ii, jj, kk, ivx) * uRef + &
                                flowDoms(nn, level, 1)%w(ii, jj, kk, ivx) * uRefd
                        u(2) = flowDoms(nn, level, 1)%w(ii, jj, kk, ivy) * uRef
                        ud(2) = flowDomsd(nn, level, 1)%w(ii, jj, kk, ivy) * uRef + &
                                flowDoms(nn, level, 1)%w(ii, jj, kk, ivy) * uRefd
                        u(3) = flowDoms(nn, level, 1)%w(ii, jj, kk, ivz) * uRef
                        ud(3) = flowDomsd(nn, level, 1)%w(ii, jj, kk, ivz) * uRef + &
                                flowDoms(nn, level, 1)%w(ii, jj, kk, ivz) * uRefd

                        va = dot_product(u, ea); vad = dot_product(ud, ea)
                        vr = dot_product(u, er); vrd = dot_product(ud, er) + dot_product(u, erd)
                        vt = dot_product(u, et); vtd = dot_product(ud, et) + dot_product(u, etd)
                        v2 = va * va + vr * vr + vt * vt
                        v2d = two * (va * vad + vr * vrd + vt * vtd)

                        if (rho * RGasDim > 1.0e-12_realType) then
                            tsDen = rho * RGasDim; tsDend = rhod * RGasDim
                        else
                            tsDen = 1.0e-12_realType; tsDend = zero
                        end if
                        if (pSI / tsDen > 1.0_realType) then
                            ts = pSI / tsDen
                            tsd = (pSId * tsDen - pSI * tsDend) / (tsDen * tsDen)
                        else
                            ts = 1.0_realType; tsd = zero
                        end if
                        ht = cpDim * ts + half * v2
                        htd = cpDim * tsd + half * v2d

                        if (gam * RGasDim * ts > 1.0_realType) then
                            mDen = gam * RGasDim * ts; mDend = gam * RGasDim * tsd
                        else
                            mDen = 1.0_realType; mDend = zero
                        end if
                        m2 = v2 / mDen
                        m2d = (v2d * mDen - v2 * mDend) / (mDen * mDen)
                        fac = one + half * gm1 * m2
                        facd = half * gm1 * m2d
                        ttLoc = ts * fac
                        ttLocd = tsd * fac + ts * facd
                        ptLoc = pSI * (fac**govgm1)
                        ptLocd = pSId * (fac**govgm1) + pSI * govgm1 * (fac**(govgm1 - one)) * facd

                        if (equations == RANSEquations .and. nt2 >= nt1) then
                            if (flowDoms(nn, level, 1)%w(ii, jj, kk, nt1) * nuRef > zero) then
                                nuSI = flowDoms(nn, level, 1)%w(ii, jj, kk, nt1) * nuRef
                                nuSId = flowDomsd(nn, level, 1)%w(ii, jj, kk, nt1) * nuRef + &
                                        flowDoms(nn, level, 1)%w(ii, jj, kk, nt1) * nuRefd
                            else
                                nuSI = zero; nuSId = zero
                            end if
                        else
                            nuSI = zero; nuSId = zero
                        end if

                        dm = rho * va * dA
                        dmd = rhod * va * dA + rho * vad * dA + rho * va * dAd
                        if (r > 1.0e-6_realType) then
                            rSafe = r; rSafed = rd
                        else
                            rSafe = 1.0e-6_realType; rSafed = zero
                        end if
                        swirlLoc = rho * vt * vt / rSafe
                        swirlLocd = ((rhod * vt * vt + two * rho * vt * vtd) * rSafe - rho * vt * vt * rSafed) / (rSafe * rSafe)

                        locSums(1, b)  = locSums(1, b)  + dA
                        locSumsd(1, b) = locSumsd(1, b) + dAd
                        locSums(2, b)  = locSums(2, b)  + r * dA
                        locSumsd(2, b) = locSumsd(2, b) + rd * dA + r * dAd
                        locSums(3, b)  = locSums(3, b)  + dm
                        locSumsd(3, b) = locSumsd(3, b) + dmd
                        locSums(4, b)  = locSums(4, b)  + (pSI + rho * va * va) * dA
                        locSumsd(4, b) = locSumsd(4, b) + &
                            (pSId + rhod * va * va + two * rho * va * vad) * dA + &
                            (pSI + rho * va * va) * dAd
                        locSums(5, b)  = locSums(5, b)  + dm * vr
                        locSumsd(5, b) = locSumsd(5, b) + dmd * vr + dm * vrd
                        locSums(6, b)  = locSums(6, b)  + dm * vt
                        locSumsd(6, b) = locSumsd(6, b) + dmd * vt + dm * vtd
                        locSums(7, b)  = locSums(7, b)  + dm * ht
                        locSumsd(7, b) = locSumsd(7, b) + dmd * ht + dm * htd
                        locSums(8, b)  = locSums(8, b)  + dm * nuSI
                        locSumsd(8, b) = locSumsd(8, b) + dmd * nuSI + dm * nuSId
                        locSums(9, b)  = locSums(9, b)  + pSI * dA
                        locSumsd(9, b) = locSumsd(9, b) + pSId * dA + pSI * dAd
                        locSums(10, b) = locSums(10, b) + rho * dA
                        locSumsd(10, b) = locSumsd(10, b) + rhod * dA + rho * dAd
                        locSums(11, b) = locSums(11, b) + ptLoc * dA
                        locSumsd(11, b) = locSumsd(11, b) + ptLocd * dA + ptLoc * dAd
                        locSums(12, b) = locSums(12, b) + ttLoc * dA
                        locSumsd(12, b) = locSumsd(12, b) + ttLocd * dA + ttLoc * dAd
                        locSums(13, b) = locSums(13, b) + va * dA
                        locSumsd(13, b) = locSumsd(13, b) + vad * dA + va * dAd
                        locSums(14, b) = locSums(14, b) + swirlLoc * dA
                        locSumsd(14, b) = locSumsd(14, b) + swirlLocd * dA + swirlLoc * dAd
                    end do
                end do
            end do
        end do

        call mpi_allreduce(locSums, globSums, int(14 * nBands), adflow_real, MPI_SUM, ADflow_comm_world, ierr)
        call mpi_allreduce(locSumsd, globSumsd, int(14 * nBands), adflow_real, MPI_SUM, ADflow_comm_world, ierr)

        nValid = 0
        do b = 1, nBands
            Ab = globSums(1, b); Abd = globSumsd(1, b)
            if (Ab <= 1.0e-20_realType) cycle

            Rb = globSums(2, b) / Ab
            Rbd = (globSumsd(2, b) - Rb * Abd) / Ab
            Fm = globSums(3, b); Fmd = globSumsd(3, b)
            Fma = globSums(4, b); Fmad = globSumsd(4, b)
            Fmr = globSums(5, b); Fmrd = globSumsd(5, b)
            Fmt = globSums(6, b); Fmtd = globSumsd(6, b)
            Fe = globSums(7, b); Fed = globSumsd(7, b)
            Fnu = globSums(8, b); Fnud = globSumsd(8, b)

            fm_a = Fm / Ab; fm_ad = (Fmd - fm_a * Abd) / Ab
            fa_a = Fma / Ab; fa_ad = (Fmad - fa_a * Abd) / Ab
            fr_a = Fmr / Ab; fr_ad = (Fmrd - fr_a * Abd) / Ab
            ft_a = Fmt / Ab; ft_ad = (Fmtd - ft_a * Abd) / Ab
            fe_a = Fe / Ab; fe_ad = (Fed - fe_a * Abd) / Ab

            useMixed = .false.
            if (fm_a > 1.0e-8_realType) then
                vrb = fr_a / fm_a; vrbd = (fr_ad - vrb * fm_ad) / fm_a
                vtb = ft_a / fm_a; vtbd = (ft_ad - vtb * fm_ad) / fm_a
                htb = fe_a / fm_a; htbd = (fe_ad - htb * fm_ad) / fm_a
                Bq = (gam / (gam + one)) * (fa_a / fm_a)
                Bqd = (gam / (gam + one)) * (fa_ad * fm_a - fa_a * fm_ad) / (fm_a * fm_a)
                Cq = (gm1 / (gam + one)) * (two * htb - vrb * vrb - vtb * vtb)
                Cqd = (gm1 / (gam + one)) * (two * htbd - two * vrb * vrbd - two * vtb * vtbd)
                disc = Bq * Bq - Cq
                if (disc > zero) then
                    sqD = sqrt(disc)
                    vab = Bq - sqD
                    if (vab > zero) then
                        rhob = fm_a / vab
                        pb = fa_a - fm_a * vab
                        if (pb > zero .and. rhob > zero) then
                            tsb = pb / (rhob * RGasDim)
                            asnd = sqrt(max(gam * RGasDim * tsb, 1.0_realType))
                            if (vab / asnd >= machLimit) then
                                discd = two * Bq * Bqd - Cqd
                                sqDd = half * discd / sqD
                                vabd = Bqd - sqDd
                                rhobd = (fm_ad - rhob * vabd) / vab
                                pbd = fa_ad - fm_ad * vab - fm_a * vabd
                                tsbd = (pbd * rhob - pb * rhobd) / (rhob * rhob * RGasDim)
                                ttb = htb / cpDim
                                ttbd = htbd / cpDim
                                ptb = pb * ((ttb / tsb)**govgm1)
                                ptbd = pbd * ((ttb / tsb)**govgm1) + &
                                       pb * govgm1 * ((ttb / tsb)**(govgm1 - one)) * (ttbd * tsb - ttb * tsbd) / (tsb * tsb)
                                if (Fnu / Fm > zero) then
                                    nub = Fnu / Fm
                                    nubd = (Fnud - nub * Fmd) / Fm
                                else
                                    nub = zero; nubd = zero
                                end if
                                useMixed = .true.
                            end if
                        end if
                    end if
                end if
            end if

            if (.not. useMixed) then
                if (globSums(9, b) / Ab > 100.0_realType) then
                    pb = globSums(9, b) / Ab
                    pbd = (globSumsd(9, b) - pb * Abd) / Ab
                else
                    pb = 100.0_realType; pbd = zero
                end if
                if (globSums(10, b) / Ab > 1.0e-4_realType) then
                    rhob = globSums(10, b) / Ab
                    rhobd = (globSumsd(10, b) - rhob * Abd) / Ab
                else
                    rhob = 1.0e-4_realType; rhobd = zero
                end if
                if (globSums(13, b) / Ab > 1.0_realType) then
                    vab = globSums(13, b) / Ab
                    vabd = (globSumsd(13, b) - vab * Abd) / Ab
                else
                    vab = 1.0_realType; vabd = zero
                end if
                if (abs(Fm) > 1.0e-10_realType) then
                    vrb = Fmr / Fm; vrbd = (Fmrd - vrb * Fmd) / Fm
                    vtb = Fmt / Fm; vtbd = (Fmtd - vtb * Fmd) / Fm
                    if (Fnu / Fm > zero) then
                        nub = Fnu / Fm; nubd = (Fnud - nub * Fmd) / Fm
                    else
                        nub = zero; nubd = zero
                    end if
                else
                    vrb = zero; vrbd = zero; vtb = zero; vtbd = zero; nub = zero; nubd = zero
                end if
                tsb = pb / (rhob * RGasDim)
                tsbd = (pbd * rhob - pb * rhobd) / (rhob * rhob * RGasDim)
                vtot2 = vab * vab + vrb * vrb + vtb * vtb
                vtot2d = two * (vab * vabd + vrb * vrbd + vtb * vtbd)
                ttA = globSums(12, b) / Ab
                ttAd = (globSumsd(12, b) - ttA * Abd) / Ab
                ttFloor = tsb + half * vtot2 / cpDim
                ttFloord = tsbd + half * vtot2d / cpDim
                if (ttA >= ttFloor) then
                    ttb = ttA; ttbd = ttAd
                else
                    ttb = ttFloor; ttbd = ttFloord
                end if
                ptA = globSums(11, b) / Ab
                ptAd = (globSumsd(11, b) - ptA * Abd) / Ab
                if (ptA >= pb) then
                    ptb = ptA; ptbd = ptAd
                else
                    ptb = pb; ptbd = pbd
                end if
            end if

            nValid = nValid + 1
            outTable(1, nValid) = Rb;   outTabled(1, nValid) = Rbd
            outTable(2, nValid) = rhob; outTabled(2, nValid) = rhobd
            outTable(3, nValid) = pb;   outTabled(3, nValid) = pbd
            outTable(4, nValid) = ptb;  outTabled(4, nValid) = ptbd
            outTable(5, nValid) = tsb;  outTabled(5, nValid) = tsbd
            outTable(6, nValid) = ttb;  outTabled(6, nValid) = ttbd
            outTable(7, nValid) = vab;  outTabled(7, nValid) = vabd
            outTable(8, nValid) = vrb;  outTabled(8, nValid) = vrbd
            outTable(9, nValid) = vtb;  outTabled(9, nValid) = vtbd
            outTable(13, nValid) = nub; outTabled(13, nValid) = nubd
            outTable(14, nValid) = Ab;  outTabled(14, nValid) = Abd
            outTable(15, nValid) = Fm;  outTabled(15, nValid) = Fmd
            outTable(16, nValid) = globSums(14, b) / Ab
            outTabled(16, nValid) = (globSumsd(14, b) - outTable(16, nValid) * Abd) / Ab
        end do

        deallocate (rLayer)
    end subroutine computePlaneMixedOut_d

    subroutine computePlaneMixedOut_b(fid, level, nBands, axis, origin, machLimit, &
                                      useSpatial, outTableb)
        !
        ! Reverse-mode differentiation of computePlaneMixedOut.
        ! Expects identical global outTableb(16, nValid) on all ranks; propagates
        ! adjoints into local flowDomsd%w, %p, (and %x, %si/%sj/%sk if useSpatial).
        !
        use turboBC, only: getFaceCenterAndInterior, getCylBasis
        use block, only: flowDoms, flowDomsd, nDom
        use communication, only: adflow_comm_world
        use flowVarRefState, only: pRef, pRefd, rhoRef, rhoRefd, muRef, muRefd, uRef, uRefd, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: fid, level, nBands
        real(kind=realType), intent(in) :: axis(3), origin(3), machLimit
        logical, intent(in) :: useSpatial
        real(kind=realType), intent(in) :: outTableb(16, nBands)

        integer :: ierr
        integer(kind=intType) :: nn, mm, i, j, ii, jj, kk, b, i0, i1, j0, j1, nLayers, kValid
        real(kind=realType), allocatable :: rLayer(:)
        real(kind=realType) :: xc(3), r, ea(3), er(3), et(3), dA
        real(kind=realType) :: rho, pSI, u(3), va, vr, vt, v2, ts, tsDen, ht, nuSI, nuRef, cpDim, gam, gm1, govgm1
        real(kind=realType) :: m2, mDen, fac, ptLoc, ttLoc, dm, rSafe, swirlLoc
        real(kind=realType) :: locSums(14, nBands), globSums(14, nBands), globSumsb(14, nBands)
        real(kind=realType) :: Ab, Rb, Fm, Fma, Fmr, Fmt, Fe, Fnu, fm_a, fa_a, fr_a, ft_a, fe_a
        real(kind=realType) :: vrb, vtb, htb, vab, rhob, pb, tsb, ttb, ptb, nub, asnd, Bq, Cq, disc, sqD
        real(kind=realType) :: ttA, ttFloor, ptA, vtot2
        ! Band adjoints
        real(kind=realType) :: Abb, Rbb, Fmb, Fmab, Fmrb, Fmtb, Feb, Fnub
        real(kind=realType) :: fm_ab, fa_ab, fr_ab, ft_ab, fe_ab
        real(kind=realType) :: vrbb, vtbb, htbb, vabb, rhobb, pbb, tsbb, ttbb, ptbb, nubb
        real(kind=realType) :: Bqb, Cqb, discb, sqDb, ratio, tRatioB, ttAb, ttFloorb, ptAb, vtot2b, s14b
        ! Cell adjoints
        real(kind=realType) :: sb(14), dAb, rCb, dmb, pSIb, rhobC, vabC, vrbC, vtbC, htbC, nuSIb
        real(kind=realType) :: ptLocb, ttLocb, swirlLocb, rSafeb, facb, m2b, tsbC, v2b, ub(3), erb(3), etb(3), xcb(3)
        real(kind=realType) :: nuRefb, mDenb, tsDenb
        logical :: useMixed

        gam = gammaConstant; gm1 = gam - one; govgm1 = gam / gm1
        cpDim = gam * RGasDim / gm1
        nuRef = muRef / max(rhoRef, eps)

        call discoverRadialLayers(fid, level, axis, origin, rLayer, nLayers)
        if (nLayers < 1) then
            deallocate (rLayer)
            return
        end if

        ! Recompute primal globSums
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
                        b = findBandForRadius(r, nLayers, rLayer, nBands)
                        if (dA <= 1.0e-30_realType) cycle

                        rho = flowDoms(nn, level, 1)%w(ii, jj, kk, irho) * rhoRef
                        pSI = flowDoms(nn, level, 1)%p(ii, jj, kk) * pRef
                        u = (/flowDoms(nn, level, 1)%w(ii, jj, kk, ivx) * uRef, &
                              flowDoms(nn, level, 1)%w(ii, jj, kk, ivy) * uRef, &
                              flowDoms(nn, level, 1)%w(ii, jj, kk, ivz) * uRef/)
                        va = dot_product(u, ea); vr = dot_product(u, er); vt = dot_product(u, et)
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

                        locSums(1, b)  = locSums(1, b)  + dA
                        locSums(2, b)  = locSums(2, b)  + r * dA
                        locSums(3, b)  = locSums(3, b)  + dm
                        locSums(4, b)  = locSums(4, b)  + (pSI + rho * va * va) * dA
                        locSums(5, b)  = locSums(5, b)  + dm * vr
                        locSums(6, b)  = locSums(6, b)  + dm * vt
                        locSums(7, b)  = locSums(7, b)  + dm * ht
                        locSums(8, b)  = locSums(8, b)  + dm * nuSI
                        locSums(9, b)  = locSums(9, b)  + pSI * dA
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

        ! Reverse Pass 3: outTableb -> globSumsb
        globSumsb = zero
        kValid = 0
        do b = 1, nBands
            Ab = globSums(1, b)
            if (Ab <= 1.0e-20_realType) cycle
            kValid = kValid + 1

            Rbb   = outTableb(1, kValid)
            rhobb = outTableb(2, kValid)
            pbb   = outTableb(3, kValid)
            ptbb  = outTableb(4, kValid)
            tsbb  = outTableb(5, kValid)
            ttbb  = outTableb(6, kValid)
            vabb  = outTableb(7, kValid)
            vrbb  = outTableb(8, kValid)
            vtbb  = outTableb(9, kValid)
            nubb  = outTableb(13, kValid)
            Abb   = outTableb(14, kValid)
            Fmb   = outTableb(15, kValid)
            s14b  = outTableb(16, kValid)

            Rb = globSums(2, b) / Ab
            Fm = globSums(3, b); Fma = globSums(4, b); Fmr = globSums(5, b)
            Fmt = globSums(6, b); Fe = globSums(7, b); Fnu = globSums(8, b)
            fm_a = Fm / Ab; fa_a = Fma / Ab; fr_a = Fmr / Ab; ft_a = Fmt / Ab; fe_a = Fe / Ab

            ! Reverse outTable(16) = globSums(14)/Ab and outTable(1) = globSums(2)/Ab
            globSumsb(14, b) = globSumsb(14, b) + s14b / Ab
            Abb = Abb - (globSums(14, b) / (Ab * Ab)) * s14b
            globSumsb(2, b) = globSumsb(2, b) + Rbb / Ab
            Abb = Abb - (Rb / Ab) * Rbb

            useMixed = .false.
            if (fm_a > 1.0e-8_realType) then
                vrb = fr_a / fm_a; vtb = ft_a / fm_a; htb = fe_a / fm_a
                Bq = (gam / (gam + one)) * (fa_a / fm_a)
                Cq = (gm1 / (gam + one)) * (two * htb - vrb * vrb - vtb * vtb)
                disc = Bq * Bq - Cq
                if (disc > zero) then
                    sqD = sqrt(disc)
                    vab = Bq - sqD
                    if (vab > zero) then
                        rhob = fm_a / vab
                        pb = fa_a - fm_a * vab
                        if (pb > zero .and. rhob > zero) then
                            tsb = pb / (rhob * RGasDim)
                            asnd = sqrt(max(gam * RGasDim * tsb, 1.0_realType))
                            if (vab / asnd >= machLimit) then
                                ttb = htb / cpDim
                                useMixed = .true.
                            end if
                        end if
                    end if
                end if
            end if

            Fmab = zero; Fmrb = zero; Fmtb = zero; Feb = zero; Fnub = zero
            fm_ab = zero; fa_ab = zero; fr_ab = zero; ft_ab = zero; fe_ab = zero

            if (useMixed) then
                if (Fnu / Fm > zero) then
                    Fnub = Fnub + nubb / Fm
                    Fmb = Fmb - (Fnu / (Fm * Fm)) * nubb
                end if
                ratio = ttb / tsb
                pbb = pbb + (ratio**govgm1) * ptbb
                tRatioB = pb * govgm1 * (ratio**(govgm1 - one)) * ptbb
                ttbb = ttbb + tRatioB / tsb
                tsbb = tsbb - (ttb / (tsb * tsb)) * tRatioB
                htbb = ttbb / cpDim
                pbb = pbb + tsbb / (rhob * RGasDim)
                rhobb = rhobb - (pb / (rhob * rhob * RGasDim)) * tsbb

                fa_ab = fa_ab + pbb
                fm_ab = fm_ab - vab * pbb
                vabb = vabb - fm_a * pbb

                fm_ab = fm_ab + rhobb / vab
                vabb = vabb - (fm_a / (vab * vab)) * rhobb

                Bqb = vabb
                sqDb = -vabb
                discb = half * sqDb / sqD
                Bqb = Bqb + two * Bq * discb
                Cqb = -discb

                htbb = htbb + (gm1 / (gam + one)) * two * Cqb
                vrbb = vrbb - (gm1 / (gam + one)) * two * vrb * Cqb
                vtbb = vtbb - (gm1 / (gam + one)) * two * vtb * Cqb

                fa_ab = fa_ab + (gam / (gam + one)) * Bqb / fm_a
                fm_ab = fm_ab - (gam / (gam + one)) * (fa_a / (fm_a * fm_a)) * Bqb

                fe_ab = fe_ab + htbb / fm_a; fm_ab = fm_ab - (htb / fm_a) * htbb
                ft_ab = ft_ab + vtbb / fm_a; fm_ab = fm_ab - (vtb / fm_a) * vtbb
                fr_ab = fr_ab + vrbb / fm_a; fm_ab = fm_ab - (vrb / fm_a) * vrbb

                Fmb = Fmb + fm_ab / Ab; Abb = Abb - (fm_a / Ab) * fm_ab
                Fmab = Fmab + fa_ab / Ab; Abb = Abb - (fa_a / Ab) * fa_ab
                Fmrb = Fmrb + fr_ab / Ab; Abb = Abb - (fr_a / Ab) * fr_ab
                Fmtb = Fmtb + ft_ab / Ab; Abb = Abb - (ft_a / Ab) * ft_ab
                Feb = Feb + fe_ab / Ab; Abb = Abb - (fe_a / Ab) * fe_ab
            else
                pb = max(globSums(9, b) / Ab, 100.0_realType)
                rhob = max(globSums(10, b) / Ab, 1.0e-4_realType)
                vab = max(globSums(13, b) / Ab, 1.0_realType)
                if (abs(Fm) > 1.0e-10_realType) then
                    vrb = Fmr / Fm; vtb = Fmt / Fm
                else
                    vrb = zero; vtb = zero
                end if
                tsb = pb / (rhob * RGasDim)
                vtot2 = vab * vab + vrb * vrb + vtb * vtb
                ttA = globSums(12, b) / Ab
                ttFloor = tsb + half * vtot2 / cpDim
                ptA = globSums(11, b) / Ab

                if (ptA >= pb) then
                    ptAb = ptbb
                else
                    ptAb = zero; pbb = pbb + ptbb
                end if
                globSumsb(11, b) = globSumsb(11, b) + ptAb / Ab
                Abb = Abb - (ptA / Ab) * ptAb

                if (ttA >= ttFloor) then
                    ttAb = ttbb; ttFloorb = zero
                else
                    ttAb = zero; ttFloorb = ttbb
                end if
                globSumsb(12, b) = globSumsb(12, b) + ttAb / Ab
                Abb = Abb - (ttA / Ab) * ttAb
                tsbb = tsbb + ttFloorb
                vtot2b = half * ttFloorb / cpDim
                vabb = vabb + two * vab * vtot2b
                vrbb = vrbb + two * vrb * vtot2b
                vtbb = vtbb + two * vtb * vtot2b

                pbb = pbb + tsbb / (rhob * RGasDim)
                rhobb = rhobb - (pb / (rhob * rhob * RGasDim)) * tsbb

                if (abs(Fm) > 1.0e-10_realType) then
                    if (Fnu / Fm > zero) then
                        Fnub = Fnub + nubb / Fm
                        Fmb = Fmb - (Fnu / (Fm * Fm)) * nubb
                    end if
                    Fmtb = Fmtb + vtbb / Fm; Fmb = Fmb - (vtb / Fm) * vtbb
                    Fmrb = Fmrb + vrbb / Fm; Fmb = Fmb - (vrb / Fm) * vrbb
                end if
                if (globSums(13, b) / Ab > 1.0_realType) then
                    globSumsb(13, b) = globSumsb(13, b) + vabb / Ab
                    Abb = Abb - (vab / Ab) * vabb
                end if
                if (globSums(10, b) / Ab > 1.0e-4_realType) then
                    globSumsb(10, b) = globSumsb(10, b) + rhobb / Ab
                    Abb = Abb - (rhob / Ab) * rhobb
                end if
                if (globSums(9, b) / Ab > 100.0_realType) then
                    globSumsb(9, b) = globSumsb(9, b) + pbb / Ab
                    Abb = Abb - (pb / Ab) * pbb
                end if
            end if

            globSumsb(1, b) = globSumsb(1, b) + Abb
            globSumsb(3, b) = globSumsb(3, b) + Fmb
            globSumsb(4, b) = globSumsb(4, b) + Fmab
            globSumsb(5, b) = globSumsb(5, b) + Fmrb
            globSumsb(6, b) = globSumsb(6, b) + Fmtb
            globSumsb(7, b) = globSumsb(7, b) + Feb
            globSumsb(8, b) = globSumsb(8, b) + Fnub
        end do

        ! Reverse Pass 2: globSumsb -> local flowDomsd%w, %p, (%x, %si/%sj/%sk)
        nuRefb = zero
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
                        b = findBandForRadius(r, nLayers, rLayer, nBands)
                        if (dA <= 1.0e-30_realType) cycle

                        sb = globSumsb(:, b)
                        if (sum(abs(sb)) == zero) cycle

                        rho = flowDoms(nn, level, 1)%w(ii, jj, kk, irho) * rhoRef
                        pSI = flowDoms(nn, level, 1)%p(ii, jj, kk) * pRef
                        u = (/flowDoms(nn, level, 1)%w(ii, jj, kk, ivx) * uRef, &
                              flowDoms(nn, level, 1)%w(ii, jj, kk, ivy) * uRef, &
                              flowDoms(nn, level, 1)%w(ii, jj, kk, ivz) * uRef/)
                        va = dot_product(u, ea); vr = dot_product(u, er); vt = dot_product(u, et)
                        v2 = va * va + vr * vr + vt * vt
                        tsDen = max(rho * RGasDim, 1.0e-12_realType)
                        ts = max(pSI / tsDen, 1.0_realType)
                        ht = cpDim * ts + half * v2
                        mDen = max(gam * RGasDim * ts, 1.0_realType)
                        m2 = v2 / mDen
                        fac = one + half * gm1 * m2
                        ttLoc = ts * fac
                        ptLoc = pSI * (fac**govgm1)
                        if (equations == RANSEquations .and. nt2 >= nt1) then
                            nuSI = max(flowDoms(nn, level, 1)%w(ii, jj, kk, nt1) * nuRef, zero)
                        else
                            nuSI = zero
                        end if
                        dm = rho * va * dA
                        rSafe = max(r, 1.0e-6_realType)
                        swirlLoc = rho * vt * vt / rSafe

                        dAb = sb(1) + r * sb(2) + (pSI + rho * va * va) * sb(4) &
                            + pSI * sb(9) + rho * sb(10) + ptLoc * sb(11) + ttLoc * sb(12) &
                            + va * sb(13) + swirlLoc * sb(14)
                        rCb = dA * sb(2)
                        dmb = sb(3) + vr * sb(5) + vt * sb(6) + ht * sb(7) + nuSI * sb(8)
                        pSIb = dA * sb(4) + dA * sb(9)
                        rhobC = va * va * dA * sb(4) + dA * sb(10)
                        vabC = two * rho * va * dA * sb(4) + dA * sb(13)
                        vrbC = dm * sb(5)
                        vtbC = dm * sb(6)
                        htbC = dm * sb(7)
                        nuSIb = dm * sb(8)
                        ptLocb = dA * sb(11)
                        ttLocb = dA * sb(12)
                        swirlLocb = dA * sb(14)

                        ! Reverse swirlLoc = rho * vt^2 / rSafe
                        rhobC = rhobC + (vt * vt / rSafe) * swirlLocb
                        vtbC = vtbC + (two * rho * vt / rSafe) * swirlLocb
                        rSafeb = -(swirlLoc / rSafe) * swirlLocb
                        if (r > 1.0e-6_realType) rCb = rCb + rSafeb

                        ! Reverse dm = rho * va * dA
                        rhobC = rhobC + va * dA * dmb
                        vabC = vabC + rho * dA * dmb
                        dAb = dAb + rho * va * dmb

                        ! Reverse nuSI
                        if (equations == RANSEquations .and. nt2 >= nt1) then
                            if (flowDoms(nn, level, 1)%w(ii, jj, kk, nt1) * nuRef > zero) then
                                flowDomsd(nn, level, 1)%w(ii, jj, kk, nt1) = &
                                    flowDomsd(nn, level, 1)%w(ii, jj, kk, nt1) + nuRef * nuSIb
                                nuRefb = nuRefb + flowDoms(nn, level, 1)%w(ii, jj, kk, nt1) * nuSIb
                            end if
                        end if

                        ! Reverse ptLoc, ttLoc, fac, m2
                        pSIb = pSIb + (fac**govgm1) * ptLocb
                        facb = pSI * govgm1 * (fac**(govgm1 - one)) * ptLocb + ts * ttLocb
                        tsbC = fac * ttLocb + cpDim * htbC
                        m2b = half * gm1 * facb
                        v2b = half * htbC + m2b / mDen
                        mDenb = -(v2 / (mDen * mDen)) * m2b
                        if (gam * RGasDim * ts > 1.0_realType) tsbC = tsbC + gam * RGasDim * mDenb

                        ! Reverse ts
                        if (pSI / tsDen > 1.0_realType) then
                            pSIb = pSIb + tsbC / tsDen
                            tsDenb = -(pSI / (tsDen * tsDen)) * tsbC
                            if (rho * RGasDim > 1.0e-12_realType) rhobC = rhobC + RGasDim * tsDenb
                        end if

                        ! Reverse v2, va, vr, vt
                        vabC = vabC + two * va * v2b
                        vrbC = vrbC + two * vr * v2b
                        vtbC = vtbC + two * vt * v2b
                        ub = vabC * ea + vrbC * er + vtbC * et
                        erb = vrbC * u
                        etb = vtbC * u

                        flowDomsd(nn, level, 1)%w(ii, jj, kk, irho) = flowDomsd(nn, level, 1)%w(ii, jj, kk, irho) + rhoRef * rhobC
                        flowDomsd(nn, level, 1)%p(ii, jj, kk) = flowDomsd(nn, level, 1)%p(ii, jj, kk) + pRef * pSIb
                        flowDomsd(nn, level, 1)%w(ii, jj, kk, ivx) = flowDomsd(nn, level, 1)%w(ii, jj, kk, ivx) + uRef * ub(1)
                        flowDomsd(nn, level, 1)%w(ii, jj, kk, ivy) = flowDomsd(nn, level, 1)%w(ii, jj, kk, ivy) + uRef * ub(2)
                        flowDomsd(nn, level, 1)%w(ii, jj, kk, ivz) = flowDomsd(nn, level, 1)%w(ii, jj, kk, ivz) + uRef * ub(3)

                        if (useSpatial) then
                            rhoRefd = rhoRefd + flowDoms(nn, level, 1)%w(ii, jj, kk, irho) * rhobC
                            pRefd = pRefd + flowDoms(nn, level, 1)%p(ii, jj, kk) * pSIb
                            uRefd = uRefd + flowDoms(nn, level, 1)%w(ii, jj, kk, ivx) * ub(1) &
                                          + flowDoms(nn, level, 1)%w(ii, jj, kk, ivy) * ub(2) &
                                          + flowDoms(nn, level, 1)%w(ii, jj, kk, ivz) * ub(3)
                            xcb = zero
                            call getCylBasis_b(xc, xcb, axis, origin, rCb, erb, etb)
                            call getFaceCenterAndInterior_b(nn, level, 1_intType, mm, i, j, xcb, dAb)
                        end if
                    end do
                end do
            end do
        end do

        if (useSpatial) then
            if (rhoRef > eps) then
                muRefd = muRefd + nuRefb / rhoRef
                rhoRefd = rhoRefd - (muRef / (rhoRef * rhoRef)) * nuRefb
            else
                muRefd = muRefd + nuRefb / eps
            end if
        end if

        deallocate (rLayer)
    end subroutine computePlaneMixedOut_b

    ! =========================================================================
    ! Profile Application AD (Outflow Pressure, Mixing-Plane Inlet, Radial Inlet)
    ! =========================================================================

    subroutine applyProfileOutflowPressure_lvl_d(fid, level, axis, origin, nPts, rProf, rProfd, pProfSI, pProfSId)
        use block, only: flowDoms, flowDomsd, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, pRefd
        implicit none

        integer(kind=intType), intent(in) :: fid, level, nPts
        real(kind=realType), intent(in) :: axis(3), origin(3)
        real(kind=realType), intent(in) :: rProf(nPts), rProfd(nPts), pProfSI(nPts), pProfSId(nPts)

        integer(kind=intType) :: sps, nn, mm, i, j, ii, jj, kk, iBeg, iEnd, jBeg, jEnd
        real(kind=realType) :: xc(3), xcd(3), dADum, dADumd, r, rd, ea(3), er(3), erd(3), et(3), etd(3), pSI, pSId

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
                            call getFaceCenterAndInterior_d(nn, level, sps, mm, i, j, xc, xcd, dADum, dADumd, ii, jj, kk)
                            call getCylBasis_d(xc, xcd, axis, origin, r, rd, ea, er, erd, et, etd)
                            call interp1DClamped_d(nPts, rProf, rProfd, pProfSI, pProfSId, r, rd, pSI, pSId)
                            flowDoms(nn, level, sps)%BCData(mm)%ps(i, j) = pSI / pRef
                            flowDomsd(nn, level, sps)%BCData(mm)%ps(i, j) = (pSId * pRef - pSI * pRefd) / (pRef * pRef)
                        end do
                    end do
                end do
            end do
        end do
    end subroutine applyProfileOutflowPressure_lvl_d

    subroutine applyProfileOutflowPressure_lvl_b(fid, level, axis, origin, nPts, rProf, rProfGlob_b, &
                                                 pProfSI, pProfGlob_b, useSpatial)
        use turboBC, only: getFaceCenterAndInterior, getCylBasis, interp1DClamped
        use block, only: flowDoms, flowDomsd, nDom
        use communication, only: adflow_comm_world
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, pRefd
        implicit none

        integer(kind=intType), intent(in) :: fid, level, nPts
        real(kind=realType), intent(in) :: axis(3), origin(3), rProf(nPts), pProfSI(nPts)
        real(kind=realType), intent(out) :: rProfGlob_b(nPts), pProfGlob_b(nPts)
        logical, intent(in) :: useSpatial

        integer :: ierr
        integer(kind=intType) :: sps, nn, mm, i, j, ii, jj, kk, iBeg, iEnd, jBeg, jEnd
        real(kind=realType) :: xc(3), dADum, r, ea(3), er(3), et(3), pSI, psb, pSIb, rb, xcb(3), z3(3)
        real(kind=realType) :: rLoc_b(nPts), pLoc_b(nPts)

        rLoc_b = zero; pLoc_b = zero; z3 = zero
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
                            psb = flowDomsd(nn, level, sps)%BCData(mm)%ps(i, j)
                            flowDomsd(nn, level, sps)%BCData(mm)%ps(i, j) = zero
                            if (psb == zero) cycle
                            call getFaceCenterAndInterior(nn, level, sps, mm, i, j, xc, dADum, ii, jj, kk)
                            call getCylBasis(xc, axis, origin, r, ea, er, et)
                            pSI = interp1DClamped(nPts, rProf, pProfSI, r)
                            pSIb = psb / pRef
                            if (useSpatial) pRefd = pRefd - (pSI / (pRef * pRef)) * psb
                            rb = zero
                            call interp1DClamped_b(nPts, rProf, rLoc_b, pProfSI, pLoc_b, r, rb, pSIb)
                            if (useSpatial .and. rb /= zero) then
                                xcb = zero
                                call getCylBasis_b(xc, xcb, axis, origin, rb, z3, z3)
                                call getFaceCenterAndInterior_b(nn, level, sps, mm, i, j, xcb, zero)
                            end if
                        end do
                    end do
                end do
            end do
        end do

        call mpi_allreduce(rLoc_b, rProfGlob_b, int(nPts), adflow_real, MPI_SUM, ADflow_comm_world, ierr)
        call mpi_allreduce(pLoc_b, pProfGlob_b, int(nPts), adflow_real, MPI_SUM, ADflow_comm_world, ierr)
    end subroutine applyProfileOutflowPressure_lvl_b

    subroutine applyProfileInlet_lvl_d(fid, level, axis, origin, nPts, rProf, rProfd, &
                                       ptProf, ptProfd, ttProf, ttProfd, &
                                       daProf, daProfd, drProf, drProfd, dtProf, dtProfd, &
                                       nuProf, nuProfd, turbTransfer)
        use block, only: flowDoms, flowDomsd, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, pRefd, TRef, TRefd, HRef, HRefd, muRef, muRefd, rhoRef, rhoRefd, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: fid, level, nPts
        real(kind=realType), intent(in) :: axis(3), origin(3)
        real(kind=realType), intent(in) :: rProf(nPts), rProfd(nPts), ptProf(nPts), ptProfd(nPts), ttProf(nPts), ttProfd(nPts)
        real(kind=realType), intent(in) :: daProf(nPts), daProfd(nPts), drProf(nPts), drProfd(nPts), dtProf(nPts), dtProfd(nPts)
        real(kind=realType), intent(in) :: nuProf(nPts), nuProfd(nPts)
        logical, intent(in) :: turbTransfer

        integer(kind=intType) :: sps, nn, mm, i, j, ii, jj, kk, iBeg, iEnd, jBeg, jEnd
        real(kind=realType) :: xc(3), xcd(3), dADum, dADumd, r, rd, ea(3), er(3), erd(3), et(3), etd(3)
        real(kind=realType) :: ptSI, ptSId, ttSI, ttSId, daRaw, daRawd, da, dad, dr, drd, dt, dtd, nuSI, nuSId
        real(kind=realType) :: dirRaw(3), dirRawd(3), dir(3), dird(3), dmag, dmagd, htSI, htSId, cpDim, nuRef, nuRefd
        real(kind=realType) :: nDotD, nrm(3), nrmd(3), nuRat, nuRatd

        cpDim = gammaConstant * RGasDim / (gammaConstant - one)
        if (rhoRef > eps) then
            nuRef = muRef / rhoRef
            nuRefd = (muRefd * rhoRef - muRef * rhoRefd) / (rhoRef * rhoRef)
        else
            nuRef = muRef / eps; nuRefd = muRefd / eps
        end if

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
                            call getFaceCenterAndInterior_d(nn, level, sps, mm, i, j, xc, xcd, dADum, dADumd, ii, jj, kk)
                            call getCylBasis_d(xc, xcd, axis, origin, r, rd, ea, er, erd, et, etd)

                            call interp1DClamped_d(nPts, rProf, rProfd, ptProf, ptProfd, r, rd, ptSI, ptSId)
                            call interp1DClamped_d(nPts, rProf, rProfd, ttProf, ttProfd, r, rd, ttSI, ttSId)
                            call interp1DClamped_d(nPts, rProf, rProfd, daProf, daProfd, r, rd, daRaw, daRawd)
                            call interp1DClamped_d(nPts, rProf, rProfd, drProf, drProfd, r, rd, dr, drd)
                            call interp1DClamped_d(nPts, rProf, rProfd, dtProf, dtProfd, r, rd, dt, dtd)
                            call interp1DClamped_d(nPts, rProf, rProfd, nuProf, nuProfd, r, rd, nuSI, nuSId)

                            if (daRaw > 0.1_realType) then
                                da = daRaw; dad = daRawd
                            else
                                da = 0.1_realType; dad = zero
                            end if
                            dirRaw = da * ea + dr * er + dt * et
                            dirRawd = dad * ea + drd * er + dr * erd + dtd * et + dt * etd
                            dmag = sqrt(max(eps, sum(dirRaw**2)))
                            if (sum(dirRaw**2) > eps) then
                                dmagd = dot_product(dirRaw, dirRawd) / dmag
                            else
                                dmagd = zero
                            end if
                            dir = dirRaw / dmag
                            dird = (dirRawd - dir * dmagd) / dmag

                            nrm = flowDoms(nn, level, sps)%BCData(mm)%norm(i, j, 1:3)
                            nrmd = flowDomsd(nn, level, sps)%BCData(mm)%norm(i, j, 1:3)
                            nDotD = dot_product(dir, nrm)
                            if (nDotD > -0.05_realType) then
                                dirRaw = -nrm; dirRawd = -nrmd
                                dmag = sqrt(max(eps, sum(dirRaw**2)))
                                if (sum(dirRaw**2) > eps) then
                                    dmagd = dot_product(dirRaw, dirRawd) / dmag
                                else
                                    dmagd = zero
                                end if
                                dir = dirRaw / dmag
                                dird = (dirRawd - dir * dmagd) / dmag
                            end if

                            htSI = cpDim * ttSI; htSId = cpDim * ttSId
                            flowDoms(nn, level, sps)%BCData(mm)%ptInlet(i, j) = ptSI / pRef
                            flowDomsd(nn, level, sps)%BCData(mm)%ptInlet(i, j) = (ptSId * pRef - ptSI * pRefd) / (pRef * pRef)
                            flowDoms(nn, level, sps)%BCData(mm)%ttInlet(i, j) = ttSI / TRef
                            flowDomsd(nn, level, sps)%BCData(mm)%ttInlet(i, j) = (ttSId * TRef - ttSI * TRefd) / (TRef * TRef)
                            flowDoms(nn, level, sps)%BCData(mm)%htInlet(i, j) = htSI / HRef
                            flowDomsd(nn, level, sps)%BCData(mm)%htInlet(i, j) = (htSId * HRef - htSI * HRefd) / (HRef * HRef)
                            flowDoms(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j) = dir(1)
                            flowDomsd(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j) = dird(1)
                            flowDoms(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j) = dir(2)
                            flowDomsd(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j) = dird(2)
                            flowDoms(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j) = dir(3)
                            flowDomsd(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j) = dird(3)

                            if (turbTransfer .and. equations == RANSEquations .and. nt2 >= nt1) then
                                if (associated(flowDoms(nn, level, sps)%BCData(mm)%turbInlet)) then
                                    nuRat = nuSI / nuRef
                                    if (nuRat > 1.0e-12_realType) then
                                        nuRatd = (nuSId * nuRef - nuSI * nuRefd) / (nuRef * nuRef)
                                        flowDoms(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = nuRat
                                        flowDomsd(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = nuRatd
                                    else
                                        flowDoms(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = 1.0e-12_realType
                                        flowDomsd(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = zero
                                    end if
                                end if
                            end if
                        end do
                    end do
                end do
            end do
        end do
    end subroutine applyProfileInlet_lvl_d

    subroutine applyProfileInlet_lvl_b(fid, level, axis, origin, nPts, rProf, rGlob_b, &
                                       ptProf, ptGlob_b, ttProf, ttGlob_b, &
                                       daProf, daGlob_b, drProf, drGlob_b, dtProf, dtGlob_b, &
                                       nuProf, nuGlob_b, turbTransfer, useSpatial)
        use turboBC, only: getFaceCenterAndInterior, getCylBasis, interp1DClamped
        use block, only: flowDoms, flowDomsd, nDom
        use communication, only: adflow_comm_world
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, pRefd, TRef, TRefd, HRef, HRefd, muRef, muRefd, rhoRef, rhoRefd, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: fid, level, nPts
        real(kind=realType), intent(in) :: axis(3), origin(3)
        real(kind=realType), intent(in) :: rProf(nPts), ptProf(nPts), ttProf(nPts)
        real(kind=realType), intent(in) :: daProf(nPts), drProf(nPts), dtProf(nPts), nuProf(nPts)
        real(kind=realType), intent(out) :: rGlob_b(nPts), ptGlob_b(nPts), ttGlob_b(nPts)
        real(kind=realType), intent(out) :: daGlob_b(nPts), drGlob_b(nPts), dtGlob_b(nPts), nuGlob_b(nPts)
        logical, intent(in) :: turbTransfer, useSpatial

        integer :: ierr
        integer(kind=intType) :: sps, nn, mm, i, j, ii, jj, kk, iBeg, iEnd, jBeg, jEnd
        real(kind=realType) :: xc(3), dADum, r, ea(3), er(3), et(3)
        real(kind=realType) :: ptSI, ttSI, daRaw, da, dr, dt, nuSI, dirRaw(3), dir(3), dmag, htSI, cpDim, nuRef
        real(kind=realType) :: nrm(3), nDotD, nuRat
        real(kind=realType) :: ptb, ttb, htb, dirb(3), turb_b, ptSIb, ttSIb, nuSIb, nuRefb
        real(kind=realType) :: dirRawb(3), dab, daRawb, drb, dtb, rb, erb(3), etb(3), xcb(3)
        real(kind=realType) :: locPack(7 * nPts), globPack(7 * nPts)
        real(kind=realType) :: rL(nPts), ptL(nPts), ttL(nPts), daL(nPts), drL(nPts), dtL(nPts), nuL(nPts)

        cpDim = gammaConstant * RGasDim / (gammaConstant - one)
        nuRef = muRef / max(rhoRef, eps)
        rL = zero; ptL = zero; ttL = zero; daL = zero; drL = zero; dtL = zero; nuL = zero
        nuRefb = zero

        do sps = 1, nTimeIntervalsSpectral
            do nn = 1, nDom
                do mm = 1, flowDoms(nn, level, sps)%nBocos
                    if (flowDoms(nn, level, sps)%BCType(mm) /= SubsonicInflow) cycle
                    if (flowDoms(nn, level, sps)%BCData(mm)%famID /= fid) cycle
                    iBeg = flowDoms(nn, level, sps)%BCData(mm)%icBeg
                    iEnd = flowDoms(nn, level, sps)%BCData(mm)%icEnd
                    jBeg = flowDoms(nn, level, sps)%BCData(mm)%jcBeg
                    jEnd = flowDoms(nn, level, sps)%BCData(mm)%jcEnd
                    do j = jBeg, jEnd
                        do i = iBeg, iEnd
                            ptb = flowDomsd(nn, level, sps)%BCData(mm)%ptInlet(i, j)
                            ttb = flowDomsd(nn, level, sps)%BCData(mm)%ttInlet(i, j)
                            htb = flowDomsd(nn, level, sps)%BCData(mm)%htInlet(i, j)
                            dirb(1) = flowDomsd(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j)
                            dirb(2) = flowDomsd(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j)
                            dirb(3) = flowDomsd(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j)
                            flowDomsd(nn, level, sps)%BCData(mm)%ptInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%ttInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%htInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j) = zero

                            turb_b = zero
                            if (turbTransfer .and. equations == RANSEquations .and. nt2 >= nt1) then
                                if (associated(flowDoms(nn, level, sps)%BCData(mm)%turbInlet)) then
                                    turb_b = flowDomsd(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1)
                                    flowDomsd(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = zero
                                end if
                            end if

                            if (abs(ptb) + abs(ttb) + abs(htb) + sum(abs(dirb)) + abs(turb_b) == zero) cycle

                            call getFaceCenterAndInterior(nn, level, sps, mm, i, j, xc, dADum, ii, jj, kk)
                            call getCylBasis(xc, axis, origin, r, ea, er, et)
                            ptSI = interp1DClamped(nPts, rProf, ptProf, r)
                            ttSI = interp1DClamped(nPts, rProf, ttProf, r)
                            daRaw = interp1DClamped(nPts, rProf, daProf, r)
                            da = max(daRaw, 0.1_realType)
                            dr = interp1DClamped(nPts, rProf, drProf, r)
                            dt = interp1DClamped(nPts, rProf, dtProf, r)
                            nuSI = interp1DClamped(nPts, rProf, nuProf, r)

                            dirRaw = da * ea + dr * er + dt * et
                            dmag = sqrt(max(eps, sum(dirRaw**2)))
                            dir = dirRaw / dmag
                            nrm = flowDoms(nn, level, sps)%BCData(mm)%norm(i, j, 1:3)
                            nDotD = dot_product(dir, nrm)

                            htSI = cpDim * ttSI
                            ptSIb = ptb / pRef
                            ttSIb = ttb / TRef + cpDim * htb / HRef
                            if (useSpatial) then
                                pRefd = pRefd - (ptSI / (pRef * pRef)) * ptb
                                TRefd = TRefd - (ttSI / (TRef * TRef)) * ttb
                                HRefd = HRefd - (htSI / (HRef * HRef)) * htb
                            end if

                            nuSIb = zero
                            if (turb_b /= zero) then
                                nuRat = nuSI / nuRef
                                if (nuRat > 1.0e-12_realType) then
                                    nuSIb = turb_b / nuRef
                                    if (useSpatial) nuRefb = nuRefb - (nuSI / (nuRef * nuRef)) * turb_b
                                end if
                            end if

                            erb = zero; etb = zero; daRawb = zero; drb = zero; dtb = zero
                            if (nDotD > -0.05_realType) then
                                dirRaw = -nrm
                                dmag = sqrt(max(eps, sum(dirRaw**2)))
                                dir = dirRaw / dmag
                                if (sum(dirRaw**2) > eps) then
                                    dirRawb = (dirb - dot_product(dir, dirb) * dir) / dmag
                                else
                                    dirRawb = dirb / dmag
                                end if
                                if (useSpatial) then
                                    flowDomsd(nn, level, sps)%BCData(mm)%norm(i, j, 1:3) = &
                                        flowDomsd(nn, level, sps)%BCData(mm)%norm(i, j, 1:3) - dirRawb
                                end if
                            else
                                if (sum(dirRaw**2) > eps) then
                                    dirRawb = (dirb - dot_product(dir, dirb) * dir) / dmag
                                else
                                    dirRawb = dirb / dmag
                                end if
                                dab = dot_product(ea, dirRawb)
                                drb = dot_product(er, dirRawb)
                                dtb = dot_product(et, dirRawb)
                                erb = dr * dirRawb
                                etb = dt * dirRawb
                                if (daRaw > 0.1_realType) daRawb = dab
                            end if

                            rb = zero
                            call interp1DClamped_b(nPts, rProf, rL, ptProf, ptL, r, rb, ptSIb)
                            call interp1DClamped_b(nPts, rProf, rL, ttProf, ttL, r, rb, ttSIb)
                            call interp1DClamped_b(nPts, rProf, rL, daProf, daL, r, rb, daRawb)
                            call interp1DClamped_b(nPts, rProf, rL, drProf, drL, r, rb, drb)
                            call interp1DClamped_b(nPts, rProf, rL, dtProf, dtL, r, rb, dtb)
                            call interp1DClamped_b(nPts, rProf, rL, nuProf, nuL, r, rb, nuSIb)

                            if (useSpatial) then
                                xcb = zero
                                call getCylBasis_b(xc, xcb, axis, origin, rb, erb, etb)
                                call getFaceCenterAndInterior_b(nn, level, sps, mm, i, j, xcb, zero)
                            end if
                        end do
                    end do
                end do
            end do
        end do

        if (useSpatial .and. nuRefb /= zero) then
            if (rhoRef > eps) then
                muRefd = muRefd + nuRefb / rhoRef
                rhoRefd = rhoRefd - (muRef / (rhoRef * rhoRef)) * nuRefb
            else
                muRefd = muRefd + nuRefb / eps
            end if
        end if

        locPack(1:nPts)                = rL
        locPack(nPts + 1:2 * nPts)     = ptL
        locPack(2 * nPts + 1:3 * nPts) = ttL
        locPack(3 * nPts + 1:4 * nPts) = daL
        locPack(4 * nPts + 1:5 * nPts) = drL
        locPack(5 * nPts + 1:6 * nPts) = dtL
        locPack(6 * nPts + 1:7 * nPts) = nuL
        call mpi_allreduce(locPack, globPack, int(7 * nPts), adflow_real, MPI_SUM, ADflow_comm_world, ierr)
        rGlob_b  = globPack(1:nPts)
        ptGlob_b = globPack(nPts + 1:2 * nPts)
        ttGlob_b = globPack(2 * nPts + 1:3 * nPts)
        daGlob_b = globPack(3 * nPts + 1:4 * nPts)
        drGlob_b = globPack(4 * nPts + 1:5 * nPts)
        dtGlob_b = globPack(5 * nPts + 1:6 * nPts)
        nuGlob_b = globPack(6 * nPts + 1:7 * nPts)
    end subroutine applyProfileInlet_lvl_b

    subroutine applySingleRadialInlet_lvl_d(idx, level)
        use turboBCData, only: radialInlets
        use block, only: flowDoms, flowDomsd, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, pRefd, TRef, TRefd, HRef, HRefd, muRef, muRefd, rhoRef, rhoRefd, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: idx, level
        integer(kind=intType) :: sps, nn, mm, i, j, ii, jj, kk, iBeg, iEnd, jBeg, jEnd, fid, nPts
        real(kind=realType), allocatable :: zTab(:)
        real(kind=realType) :: xc(3), xcd(3), dADum, dADumd, r, rd, ea(3), er(3), erd(3), et(3), etd(3)
        real(kind=realType) :: ptSI, ptSId, ttSI, ttSId, alphaR, alphaRd, phiR, phiRd, nuSI, nuSId, htSI, htSId
        real(kind=realType) :: da, dad, dr, drd, dt, dtd, dirRaw(3), dirRawd(3), dir(3), dird(3), dmag, dmagd
        real(kind=realType) :: cpDim, nuRef, nuRefd

        fid = radialInlets(idx)%famID
        nPts = radialInlets(idx)%nPts
        allocate (zTab(nPts)); zTab = zero
        cpDim = gammaConstant * RGasDim / (gammaConstant - one)
        if (rhoRef > eps) then
            nuRef = muRef / rhoRef
            nuRefd = (muRefd * rhoRef - muRef * rhoRefd) / (rhoRef * rhoRef)
        else
            nuRef = muRef / eps; nuRefd = muRefd / eps
        end if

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
                            call getFaceCenterAndInterior_d(nn, level, sps, mm, i, j, xc, xcd, dADum, dADumd, ii, jj, kk)
                            call getCylBasis_d(xc, xcd, radialInlets(idx)%axis, radialInlets(idx)%origin, &
                                               r, rd, ea, er, erd, et, etd)
                            call interp1DClamped_d(nPts, radialInlets(idx)%rTab, zTab, &
                                radialInlets(idx)%ptTab, zTab, r, rd, ptSI, ptSId)
                            call interp1DClamped_d(nPts, radialInlets(idx)%rTab, zTab, &
                                radialInlets(idx)%ttTab, zTab, r, rd, ttSI, ttSId)
                            call interp1DClamped_d(nPts, radialInlets(idx)%rTab, zTab, &
                                radialInlets(idx)%alphaRadTab, zTab, r, rd, alphaR, alphaRd)
                            call interp1DClamped_d(nPts, radialInlets(idx)%rTab, zTab, &
                                radialInlets(idx)%phiRadTab, zTab, r, rd, phiR, phiRd)
                            call interp1DClamped_d(nPts, radialInlets(idx)%rTab, zTab, &
                                radialInlets(idx)%nuTildeTab, zTab, r, rd, nuSI, nuSId)

                            da = cos(phiR) * cos(alphaR)
                            dad = -sin(phiR) * cos(alphaR) * phiRd - cos(phiR) * sin(alphaR) * alphaRd
                            dr = sin(phiR); drd = cos(phiR) * phiRd
                            dt = cos(phiR) * sin(alphaR)
                            dtd = -sin(phiR) * sin(alphaR) * phiRd + cos(phiR) * cos(alphaR) * alphaRd

                            dirRaw = da * ea + dr * er + dt * et
                            dirRawd = dad * ea + drd * er + dr * erd + dtd * et + dt * etd
                            dmag = sqrt(max(eps, sum(dirRaw**2)))
                            if (sum(dirRaw**2) > eps) then
                                dmagd = dot_product(dirRaw, dirRawd) / dmag
                            else
                                dmagd = zero
                            end if
                            dir = dirRaw / dmag
                            dird = (dirRawd - dir * dmagd) / dmag

                            htSI = cpDim * ttSI; htSId = cpDim * ttSId
                            flowDoms(nn, level, sps)%BCData(mm)%ptInlet(i, j) = ptSI / pRef
                            flowDomsd(nn, level, sps)%BCData(mm)%ptInlet(i, j) = (ptSId * pRef - ptSI * pRefd) / (pRef * pRef)
                            flowDoms(nn, level, sps)%BCData(mm)%ttInlet(i, j) = ttSI / TRef
                            flowDomsd(nn, level, sps)%BCData(mm)%ttInlet(i, j) = (ttSId * TRef - ttSI * TRefd) / (TRef * TRef)
                            flowDoms(nn, level, sps)%BCData(mm)%htInlet(i, j) = htSI / HRef
                            flowDomsd(nn, level, sps)%BCData(mm)%htInlet(i, j) = (htSId * HRef - htSI * HRefd) / (HRef * HRef)
                            flowDoms(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j) = dir(1)
                            flowDomsd(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j) = dird(1)
                            flowDoms(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j) = dir(2)
                            flowDomsd(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j) = dird(2)
                            flowDoms(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j) = dir(3)
                            flowDomsd(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j) = dird(3)

                            if (equations == RANSEquations .and. nt2 >= nt1) then
                                if (associated(flowDoms(nn, level, sps)%BCData(mm)%turbInlet)) then
                                    flowDoms(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = nuSI / nuRef
                                    flowDomsd(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = &
                                        (nuSId * nuRef - nuSI * nuRefd) / (nuRef * nuRef)
                                end if
                            end if
                        end do
                    end do
                end do
            end do
        end do
        deallocate (zTab)
    end subroutine applySingleRadialInlet_lvl_d

    subroutine applySingleRadialInlet_lvl_b(idx, level, useSpatial)
        use turboBCData, only: radialInlets
        use turboBC, only: getFaceCenterAndInterior, getCylBasis, interp1DClamped
        use block, only: flowDoms, flowDomsd, nDom
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use flowVarRefState, only: pRef, pRefd, TRef, TRefd, HRef, HRefd, muRef, muRefd, rhoRef, rhoRefd, nt1, nt2
        use inputPhysics, only: equations, gammaConstant, RGasDim
        implicit none

        integer(kind=intType), intent(in) :: idx, level
        logical, intent(in) :: useSpatial

        integer(kind=intType) :: sps, nn, mm, i, j, ii, jj, kk, iBeg, iEnd, jBeg, jEnd, fid, nPts
        real(kind=realType), allocatable :: dummyB(:)
        real(kind=realType) :: xc(3), dADum, r, ea(3), er(3), et(3)
        real(kind=realType) :: ptSI, ttSI, alphaR, phiR, nuSI, htSI, da, dr, dt, dirRaw(3), dir(3), dmag, cpDim, nuRef
        real(kind=realType) :: ptb, ttb, htb, dirb(3), turb_b, ptSIb, ttSIb, nuSIb, nuRefb
        real(kind=realType) :: dirRawb(3), dab, drb, dtb, alphaRb, phiRb, rb, erb(3), etb(3), xcb(3)

        fid = radialInlets(idx)%famID
        nPts = radialInlets(idx)%nPts
        allocate (dummyB(nPts)); dummyB = zero
        cpDim = gammaConstant * RGasDim / (gammaConstant - one)
        nuRef = muRef / max(rhoRef, eps)
        nuRefb = zero

        do sps = 1, nTimeIntervalsSpectral
            do nn = 1, nDom
                do mm = 1, flowDoms(nn, level, sps)%nBocos
                    if (flowDoms(nn, level, sps)%BCType(mm) /= SubsonicInflow) cycle
                    if (flowDoms(nn, level, sps)%BCData(mm)%famID /= fid) cycle
                    iBeg = flowDoms(nn, level, sps)%BCData(mm)%icBeg
                    iEnd = flowDoms(nn, level, sps)%BCData(mm)%icEnd
                    jBeg = flowDoms(nn, level, sps)%BCData(mm)%jcBeg
                    jEnd = flowDoms(nn, level, sps)%BCData(mm)%jcEnd
                    do j = jBeg, jEnd
                        do i = iBeg, iEnd
                            ptb = flowDomsd(nn, level, sps)%BCData(mm)%ptInlet(i, j)
                            ttb = flowDomsd(nn, level, sps)%BCData(mm)%ttInlet(i, j)
                            htb = flowDomsd(nn, level, sps)%BCData(mm)%htInlet(i, j)
                            dirb(1) = flowDomsd(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j)
                            dirb(2) = flowDomsd(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j)
                            dirb(3) = flowDomsd(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j)
                            flowDomsd(nn, level, sps)%BCData(mm)%ptInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%ttInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%htInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%flowXdirInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%flowYdirInlet(i, j) = zero
                            flowDomsd(nn, level, sps)%BCData(mm)%flowZdirInlet(i, j) = zero
                            turb_b = zero
                            if (equations == RANSEquations .and. nt2 >= nt1) then
                                if (associated(flowDoms(nn, level, sps)%BCData(mm)%turbInlet)) then
                                    turb_b = flowDomsd(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1)
                                    flowDomsd(nn, level, sps)%BCData(mm)%turbInlet(i, j, nt1) = zero
                                end if
                            end if
                            if (.not. useSpatial) cycle
                            if (abs(ptb) + abs(ttb) + abs(htb) + sum(abs(dirb)) + abs(turb_b) == zero) cycle

                            call getFaceCenterAndInterior(nn, level, sps, mm, i, j, xc, dADum, ii, jj, kk)
                            call getCylBasis(xc, radialInlets(idx)%axis, radialInlets(idx)%origin, r, ea, er, et)
                            ptSI = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%ptTab, r)
                            ttSI = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%ttTab, r)
                            alphaR = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%alphaRadTab, r)
                            phiR = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%phiRadTab, r)
                            nuSI = interp1DClamped(nPts, radialInlets(idx)%rTab, radialInlets(idx)%nuTildeTab, r)

                            da = cos(phiR) * cos(alphaR); dr = sin(phiR); dt = cos(phiR) * sin(alphaR)
                            dirRaw = da * ea + dr * er + dt * et
                            dmag = sqrt(max(eps, sum(dirRaw**2)))
                            dir = dirRaw / dmag
                            htSI = cpDim * ttSI

                            ptSIb = ptb / pRef
                            ttSIb = ttb / TRef + cpDim * htb / HRef
                            nuSIb = turb_b / nuRef
                            pRefd = pRefd - (ptSI / (pRef * pRef)) * ptb
                            TRefd = TRefd - (ttSI / (TRef * TRef)) * ttb
                            HRefd = HRefd - (htSI / (HRef * HRef)) * htb
                            nuRefb = nuRefb - (nuSI / (nuRef * nuRef)) * turb_b

                            if (sum(dirRaw**2) > eps) then
                                dirRawb = (dirb - dot_product(dir, dirb) * dir) / dmag
                            else
                                dirRawb = dirb / dmag
                            end if
                            dab = dot_product(ea, dirRawb)
                            drb = dot_product(er, dirRawb)
                            dtb = dot_product(et, dirRawb)
                            erb = dr * dirRawb
                            etb = dt * dirRawb
                            phiRb = -sin(phiR) * cos(alphaR) * dab + cos(phiR) * drb - sin(phiR) * sin(alphaR) * dtb
                            alphaRb = -cos(phiR) * sin(alphaR) * dab + cos(phiR) * cos(alphaR) * dtb

                            rb = zero
                            call interp1DClamped_b(nPts, radialInlets(idx)%rTab, dummyB, &
                                radialInlets(idx)%ptTab, dummyB, r, rb, ptSIb)
                            call interp1DClamped_b(nPts, radialInlets(idx)%rTab, dummyB, &
                                radialInlets(idx)%ttTab, dummyB, r, rb, ttSIb)
                            call interp1DClamped_b(nPts, radialInlets(idx)%rTab, dummyB, &
                                radialInlets(idx)%alphaRadTab, dummyB, r, rb, alphaRb)
                            call interp1DClamped_b(nPts, radialInlets(idx)%rTab, dummyB, &
                                radialInlets(idx)%phiRadTab, dummyB, r, rb, phiRb)
                            call interp1DClamped_b(nPts, radialInlets(idx)%rTab, dummyB, &
                                radialInlets(idx)%nuTildeTab, dummyB, r, rb, nuSIb)

                            xcb = zero
                            call getCylBasis_b(xc, xcb, radialInlets(idx)%axis, radialInlets(idx)%origin, rb, erb, etb)
                            call getFaceCenterAndInterior_b(nn, level, sps, mm, i, j, xcb, zero)
                        end do
                    end do
                end do
            end do
        end do

        if (useSpatial .and. nuRefb /= zero) then
            if (rhoRef > eps) then
                muRefd = muRefd + nuRefb / rhoRef
                rhoRefd = rhoRefd - (muRef / (rhoRef * rhoRef)) * nuRefb
            else
                muRefd = muRefd + nuRefb / eps
            end if
        end if
        deallocate (dummyB)
    end subroutine applySingleRadialInlet_lvl_b

    ! =========================================================================
    ! Radial-Equilibrium Outflow AD (Forward & Reverse)
    ! =========================================================================

    subroutine updateSingleRadEq_d(idx, level)
        use turboBCData, only: radEqOutflows
        implicit none
        integer(kind=intType), intent(in) :: idx, level

        integer(kind=intType) :: nB, nValid, b, iMid
        real(kind=realType), allocatable :: tbl(:, :), tbld(:, :), rNew(:), rNewd(:), pNew(:), pNewd(:)
        real(kind=realType) :: rMid, rMidd, sMid, sMidd, dr, drd, pMid, pMidd, pFloor

        nB = radEqOutflows(idx)%nBands
        allocate (tbl(16, nB), tbld(16, nB))
        call computePlaneMixedOut_d(radEqOutflows(idx)%famID, level, nB, &
                                    radEqOutflows(idx)%axis, radEqOutflows(idx)%origin, &
                                    0.03_realType, tbl, tbld, nValid)
        if (nValid < 1) then
            deallocate (tbl, tbld)
            return
        end if

        allocate (rNew(nValid), rNewd(nValid), pNew(nValid), pNewd(nValid))
        rNew(1:nValid) = tbl(1, 1:nValid)
        rNewd(1:nValid) = tbld(1, 1:nValid)
        pMid = radEqOutflows(idx)%pMidSI
        pMidd = radEqOutflows(idx)%pMidSId

        rMid = half * (rNew(1) + rNew(nValid))
        rMidd = half * (rNewd(1) + rNewd(nValid))
        iMid = 1
        do b = 1, nValid - 1
            if (rNew(b) <= rMid .and. rNew(b + 1) >= rMid) then
                iMid = b; exit
            end if
        end do

        if (nValid == 1) then
            pNew(1) = pMid; pNewd(1) = pMidd
        else
            call interp1DClamped_d(nValid, rNew, rNewd, tbl(16, 1:nValid), tbld(16, 1:nValid), rMid, rMidd, sMid, sMidd)
            pNew(iMid) = pMid - half * (tbl(16, iMid) + sMid) * (rMid - rNew(iMid))
            pNewd(iMid) = pMidd - half * (tbld(16, iMid) + sMidd) * (rMid - rNew(iMid)) &
                                - half * (tbl(16, iMid) + sMid) * (rMidd - rNewd(iMid))
            pNew(iMid + 1) = pMid + half * (sMid + tbl(16, iMid + 1)) * (rNew(iMid + 1) - rMid)
            pNewd(iMid + 1) = pMidd + half * (sMidd + tbld(16, iMid + 1)) * (rNew(iMid + 1) - rMid) &
                                    + half * (sMid + tbl(16, iMid + 1)) * (rNewd(iMid + 1) - rMidd)
            do b = iMid + 2, nValid
                dr = rNew(b) - rNew(b - 1); drd = rNewd(b) - rNewd(b - 1)
                pNew(b) = pNew(b - 1) + half * (tbl(16, b - 1) + tbl(16, b)) * dr
                pNewd(b) = pNewd(b - 1) + half * (tbld(16, b - 1) + tbld(16, b)) * dr &
                         + half * (tbl(16, b - 1) + tbl(16, b)) * drd
            end do
            do b = iMid - 1, 1, -1
                dr = rNew(b + 1) - rNew(b); drd = rNewd(b + 1) - rNewd(b)
                pNew(b) = pNew(b + 1) - half * (tbl(16, b) + tbl(16, b + 1)) * dr
                pNewd(b) = pNewd(b + 1) - half * (tbld(16, b) + tbld(16, b + 1)) * dr &
                         - half * (tbl(16, b) + tbl(16, b + 1)) * drd
            end do
        end if

        pFloor = 0.2_realType * pMid
        do b = 1, nValid
            if (pNew(b) < pFloor) then
                pNew(b) = pFloor
                pNewd(b) = 0.2_realType * pMidd
            end if
        end do

        call applyProfileOutflowPressure_lvl_d(radEqOutflows(idx)%famID, level, &
                                               radEqOutflows(idx)%axis, radEqOutflows(idx)%origin, &
                                               nValid, rNew, rNewd, pNew, pNewd)
        deallocate (tbl, tbld, rNew, rNewd, pNew, pNewd)
    end subroutine updateSingleRadEq_d

    subroutine updateSingleRadEq_b(idx, level, useSpatial)
        use turboBCData, only: radEqOutflows
        use turboBC, only: computePlaneMixedOut, interp1DClamped
        implicit none
        integer(kind=intType), intent(in) :: idx, level
        logical, intent(in) :: useSpatial

        integer(kind=intType) :: nB, nValid, nSlicesFam, b, iMid
        real(kind=realType), allocatable :: tbl(:, :), tblb(:, :), rNew(:), rNewb(:), pRaw(:), pNew(:), pNewb(:)
        real(kind=realType) :: mdotP, omegaAx, rMid, rMidb, sMid, sMidb, dr, drb, pMid, pMidb, pFloor, sAvg

        nB = radEqOutflows(idx)%nBands
        allocate (tbl(16, nB), tblb(16, nB))
        call computePlaneMixedOut(radEqOutflows(idx)%famID, level, nB, &
                                  radEqOutflows(idx)%axis, radEqOutflows(idx)%origin, &
                                  0.03_realType, tbl, nValid, mdotP, nSlicesFam, omegaAx)
        if (nValid < 1) then
            deallocate (tbl, tblb)
            return
        end if

        allocate (rNew(nValid), rNewb(nValid), pRaw(nValid), pNew(nValid), pNewb(nValid))
        rNew(1:nValid) = tbl(1, 1:nValid)
        pMid = radEqOutflows(idx)%pMidSI

        rMid = half * (rNew(1) + rNew(nValid))
        iMid = 1
        do b = 1, nValid - 1
            if (rNew(b) <= rMid .and. rNew(b + 1) >= rMid) then
                iMid = b; exit
            end if
        end do

        if (nValid == 1) then
            pRaw(1) = pMid
        else
            sMid = interp1DClamped(nValid, rNew, tbl(16, 1:nValid), rMid)
            pRaw(iMid) = pMid - half * (tbl(16, iMid) + sMid) * (rMid - rNew(iMid))
            pRaw(iMid + 1) = pMid + half * (sMid + tbl(16, iMid + 1)) * (rNew(iMid + 1) - rMid)
            do b = iMid + 2, nValid
                dr = rNew(b) - rNew(b - 1)
                pRaw(b) = pRaw(b - 1) + half * (tbl(16, b - 1) + tbl(16, b)) * dr
            end do
            do b = iMid - 1, 1, -1
                dr = rNew(b + 1) - rNew(b)
                pRaw(b) = pRaw(b + 1) - half * (tbl(16, b) + tbl(16, b + 1)) * dr
            end do
        end if
        pFloor = 0.2_realType * pMid
        do b = 1, nValid
            pNew(b) = max(pRaw(b), pFloor)
        end do

        ! Reverse profile application (returns global MPI-reduced rNewb, pNewb)
        call applyProfileOutflowPressure_lvl_b(radEqOutflows(idx)%famID, level, &
                                               radEqOutflows(idx)%axis, radEqOutflows(idx)%origin, &
                                               nValid, rNew, rNewb, pNew, pNewb, useSpatial)

        pMidb = zero
        do b = 1, nValid
            if (pRaw(b) < pFloor) then
                pMidb = pMidb + 0.2_realType * pNewb(b)
                pNewb(b) = zero
            end if
        end do

        tblb = zero
        if (nValid == 1) then
            pMidb = pMidb + pNewb(1)
        else
            ! Reverse inward integration (forward was iMid-1 .. 1 -> reverse is 1 .. iMid-1)
            do b = 1, iMid - 1
                dr = rNew(b + 1) - rNew(b)
                sAvg = half * (tbl(16, b) + tbl(16, b + 1))
                pNewb(b + 1) = pNewb(b + 1) + pNewb(b)
                tblb(16, b) = tblb(16, b) - half * dr * pNewb(b)
                tblb(16, b + 1) = tblb(16, b + 1) - half * dr * pNewb(b)
                drb = -sAvg * pNewb(b)
                rNewb(b + 1) = rNewb(b + 1) + drb
                rNewb(b) = rNewb(b) - drb
                pNewb(b) = zero
            end do
            ! Reverse outward integration (forward was iMid+2 .. nValid -> reverse is nValid .. iMid+2)
            do b = nValid, iMid + 2, -1
                dr = rNew(b) - rNew(b - 1)
                sAvg = half * (tbl(16, b - 1) + tbl(16, b))
                pNewb(b - 1) = pNewb(b - 1) + pNewb(b)
                tblb(16, b - 1) = tblb(16, b - 1) + half * dr * pNewb(b)
                tblb(16, b) = tblb(16, b) + half * dr * pNewb(b)
                drb = sAvg * pNewb(b)
                rNewb(b) = rNewb(b) + drb
                rNewb(b - 1) = rNewb(b - 1) - drb
                pNewb(b) = zero
            end do
            ! Reverse anchor bands iMid and iMid+1
            pMidb = pMidb + pNewb(iMid + 1) + pNewb(iMid)
            sMidb = half * (rNew(iMid + 1) - rMid) * pNewb(iMid + 1) - half * (rMid - rNew(iMid)) * pNewb(iMid)
            tblb(16, iMid + 1) = tblb(16, iMid + 1) + half * (rNew(iMid + 1) - rMid) * pNewb(iMid + 1)
            tblb(16, iMid) = tblb(16, iMid) - half * (rMid - rNew(iMid)) * pNewb(iMid)

            rMidb = -half * (sMid + tbl(16, iMid + 1)) * pNewb(iMid + 1) &
                    -half * (tbl(16, iMid) + sMid) * pNewb(iMid)
            rNewb(iMid + 1) = rNewb(iMid + 1) + half * (sMid + tbl(16, iMid + 1)) * pNewb(iMid + 1)
            rNewb(iMid) = rNewb(iMid) + half * (tbl(16, iMid) + sMid) * pNewb(iMid)

            call interp1DClamped_b(nValid, rNew, rNewb, tbl(16, 1:nValid), tblb(16, 1:nValid), rMid, rMidb, sMidb)
            rNewb(1) = rNewb(1) + half * rMidb
            rNewb(nValid) = rNewb(nValid) + half * rMidb
        end if

        tblb(1, 1:nValid) = tblb(1, 1:nValid) + rNewb(1:nValid)
        radEqOutflows(idx)%pMidSId = radEqOutflows(idx)%pMidSId + pMidb

        call computePlaneMixedOut_b(radEqOutflows(idx)%famID, level, nB, &
                                    radEqOutflows(idx)%axis, radEqOutflows(idx)%origin, &
                                    0.03_realType, useSpatial, tblb)

        deallocate (tbl, tblb, rNew, rNewb, pRaw, pNew, pNewb)
    end subroutine updateSingleRadEq_b

    ! =========================================================================
    ! Bidirectional Mixing-Plane AD (Forward & Reverse)
    ! =========================================================================

    subroutine updateSingleMixingPlane_d(idx, level)
        use turboBCData, only: mixingPlanes
        implicit none
        integer(kind=intType), intent(in) :: idx, level

        integer(kind=intType) :: nB, nUp, nDn, b
        real(kind=realType), allocatable :: tblUp(:, :), tblUpd(:, :), tblDn(:, :), tblDnd(:, :)
        real(kind=realType), allocatable :: rU(:), rUd(:), ptU(:), ptUd(:), ttU(:), ttUd(:)
        real(kind=realType), allocatable :: daU(:), daUd(:), drU(:), drUd(:), dtU(:), dtUd(:), nuU(:), nuUd(:)
        real(kind=realType), allocatable :: rD(:), rDd(:), psD(:), psDd(:)
        real(kind=realType) :: v2, v2d, vmag, vmagd, da0, da0d, da1, da1d, dr1, dr1d, dt1, dt1d
        real(kind=realType) :: d2, d2d, dmag, dmagd

        nB = mixingPlanes(idx)%nBands
        allocate (tblUp(16, nB), tblUpd(16, nB), tblDn(16, nB), tblDnd(16, nB))

        call computePlaneMixedOut_d(mixingPlanes(idx)%upFamID, level, nB, &
                                    mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                    mixingPlanes(idx)%machLimit, tblUp, tblUpd, nUp)
        call computePlaneMixedOut_d(mixingPlanes(idx)%downFamID, level, nB, &
                                    mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                    mixingPlanes(idx)%machLimit, tblDn, tblDnd, nDn)
        if (nUp < 1 .or. nDn < 1) then
            deallocate (tblUp, tblUpd, tblDn, tblDnd)
            return
        end if

        allocate (rU(nUp), rUd(nUp), ptU(nUp), ptUd(nUp), ttU(nUp), ttUd(nUp), &
                  daU(nUp), daUd(nUp), drU(nUp), drUd(nUp), dtU(nUp), dtUd(nUp), nuU(nUp), nuUd(nUp))
        allocate (rD(nDn), rDd(nDn), psD(nDn), psDd(nDn))

        do b = 1, nUp
            rU(b) = tblUp(1, b); rUd(b) = tblUpd(1, b)
            ptU(b) = tblUp(4, b); ptUd(b) = tblUpd(4, b)
            ttU(b) = tblUp(6, b); ttUd(b) = tblUpd(6, b)
            nuU(b) = tblUp(13, b); nuUd(b) = tblUpd(13, b)

            v2 = tblUp(7, b)**2 + tblUp(8, b)**2 + tblUp(9, b)**2
            v2d = two * (tblUp(7, b) * tblUpd(7, b) + tblUp(8, b) * tblUpd(8, b) + tblUp(9, b) * tblUpd(9, b))
            vmag = sqrt(max(eps, v2))
            if (v2 > eps) then
                vmagd = half * v2d / vmag
            else
                vmagd = zero
            end if
            da0 = tblUp(7, b) / vmag; da0d = (tblUpd(7, b) - da0 * vmagd) / vmag
            if (da0 > 0.1_realType) then
                da1 = da0; da1d = da0d
            else
                da1 = 0.1_realType; da1d = zero
            end if
            dr1 = tblUp(8, b) / vmag; dr1d = (tblUpd(8, b) - dr1 * vmagd) / vmag
            dt1 = tblUp(9, b) / vmag; dt1d = (tblUpd(9, b) - dt1 * vmagd) / vmag

            d2 = da1 * da1 + dr1 * dr1 + dt1 * dt1
            d2d = two * (da1 * da1d + dr1 * dr1d + dt1 * dt1d)
            dmag = sqrt(max(eps, d2))
            if (d2 > eps) then
                dmagd = half * d2d / dmag
            else
                dmagd = zero
            end if
            daU(b) = da1 / dmag; daUd(b) = (da1d - daU(b) * dmagd) / dmag
            drU(b) = dr1 / dmag; drUd(b) = (dr1d - drU(b) * dmagd) / dmag
            dtU(b) = dt1 / dmag; dtUd(b) = (dt1d - dtU(b) * dmagd) / dmag
        end do

        do b = 1, nDn
            rD(b) = tblDn(1, b); rDd(b) = tblDnd(1, b)
            psD(b) = tblDn(3, b); psDd(b) = tblDnd(3, b)
        end do

        call applyProfileInlet_lvl_d(mixingPlanes(idx)%downFamID, level, &
                                     mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                     nUp, rU, rUd, ptU, ptUd, ttU, ttUd, &
                                     daU, daUd, drU, drUd, dtU, dtUd, nuU, nuUd, &
                                     mixingPlanes(idx)%turbTransfer)
        call applyProfileOutflowPressure_lvl_d(mixingPlanes(idx)%upFamID, level, &
                                               mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                               nDn, rD, rDd, psD, psDd)

        deallocate (tblUp, tblUpd, tblDn, tblDnd, rU, rUd, ptU, ptUd, ttU, ttUd, &
                    daU, daUd, drU, drUd, dtU, dtUd, nuU, nuUd, rD, rDd, psD, psDd)
    end subroutine updateSingleMixingPlane_d

    subroutine updateSingleMixingPlane_b(idx, level, useSpatial)
        use turboBCData, only: mixingPlanes
        use turboBC, only: computePlaneMixedOut
        implicit none
        integer(kind=intType), intent(in) :: idx, level
        logical, intent(in) :: useSpatial

        integer(kind=intType) :: nB, nUp, nDn, nSlUp, nSlDn, b
        real(kind=realType), allocatable :: tblUp(:, :), tblUpb(:, :), tblDn(:, :), tblDnb(:, :)
        real(kind=realType), allocatable :: rU(:), rUb(:), ptU(:), ptUb(:), ttU(:), ttUb(:)
        real(kind=realType), allocatable :: daU(:), daUb(:), drU(:), drUb(:), dtU(:), dtUb(:), nuU(:), nuUb(:)
        real(kind=realType), allocatable :: rD(:), rDb(:), psD(:), psDb(:)
        real(kind=realType) :: mdotUpP, mdotDnP, omUp, omDn
        real(kind=realType) :: v2, vmag, da0, da1, dr1, dt1, d2, dmag
        real(kind=realType) :: dmagb, da1b, dr1b, dt1b, da0b, vmagb

        nB = mixingPlanes(idx)%nBands
        allocate (tblUp(16, nB), tblUpb(16, nB), tblDn(16, nB), tblDnb(16, nB))

        call computePlaneMixedOut(mixingPlanes(idx)%upFamID, level, nB, &
                                  mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                  mixingPlanes(idx)%machLimit, tblUp, nUp, mdotUpP, nSlUp, omUp)
        call computePlaneMixedOut(mixingPlanes(idx)%downFamID, level, nB, &
                                  mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                  mixingPlanes(idx)%machLimit, tblDn, nDn, mdotDnP, nSlDn, omDn)
        if (nUp < 1 .or. nDn < 1) then
            deallocate (tblUp, tblUpb, tblDn, tblDnb)
            return
        end if

        allocate (rU(nUp), rUb(nUp), ptU(nUp), ptUb(nUp), ttU(nUp), ttUb(nUp), &
                  daU(nUp), daUb(nUp), drU(nUp), drUb(nUp), dtU(nUp), dtUb(nUp), nuU(nUp), nuUb(nUp))
        allocate (rD(nDn), rDb(nDn), psD(nDn), psDb(nDn))

        do b = 1, nUp
            rU(b) = tblUp(1, b); ptU(b) = tblUp(4, b); ttU(b) = tblUp(6, b); nuU(b) = tblUp(13, b)
            v2 = tblUp(7, b)**2 + tblUp(8, b)**2 + tblUp(9, b)**2
            vmag = sqrt(max(eps, v2))
            da1 = max(tblUp(7, b) / vmag, 0.1_realType)
            dr1 = tblUp(8, b) / vmag
            dt1 = tblUp(9, b) / vmag
            d2 = da1 * da1 + dr1 * dr1 + dt1 * dt1
            dmag = sqrt(max(eps, d2))
            daU(b) = da1 / dmag; drU(b) = dr1 / dmag; dtU(b) = dt1 / dmag
        end do
        do b = 1, nDn
            rD(b) = tblDn(1, b); psD(b) = tblDn(3, b)
        end do

        ! Reverse profile applications (both MPI-allreduce globally)
        call applyProfileOutflowPressure_lvl_b(mixingPlanes(idx)%upFamID, level, &
                                               mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                               nDn, rD, rDb, psD, psDb, useSpatial)
        call applyProfileInlet_lvl_b(mixingPlanes(idx)%downFamID, level, &
                                     mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                     nUp, rU, rUb, ptU, ptUb, ttU, ttUb, &
                                     daU, daUb, drU, drUb, dtU, dtUb, nuU, nuUb, &
                                     mixingPlanes(idx)%turbTransfer, useSpatial)

        tblUpb = zero; tblDnb = zero
        do b = 1, nDn
            tblDnb(1, b) = rDb(b)
            tblDnb(3, b) = psDb(b)
        end do

        do b = 1, nUp
            tblUpb(1, b) = rUb(b)
            tblUpb(4, b) = ptUb(b)
            tblUpb(6, b) = ttUb(b)
            tblUpb(13, b) = nuUb(b)

            v2 = tblUp(7, b)**2 + tblUp(8, b)**2 + tblUp(9, b)**2
            vmag = sqrt(max(eps, v2))
            da0 = tblUp(7, b) / vmag
            da1 = max(da0, 0.1_realType)
            dr1 = tblUp(8, b) / vmag
            dt1 = tblUp(9, b) / vmag
            d2 = da1 * da1 + dr1 * dr1 + dt1 * dt1
            dmag = sqrt(max(eps, d2))

            dmagb = -(daU(b) * daUb(b) + drU(b) * drUb(b) + dtU(b) * dtUb(b)) / dmag
            if (d2 > eps) then
                da1b = daUb(b) / dmag + (da1 / dmag) * dmagb
                dr1b = drUb(b) / dmag + (dr1 / dmag) * dmagb
                dt1b = dtUb(b) / dmag + (dt1 / dmag) * dmagb
            else
                da1b = daUb(b) / dmag; dr1b = drUb(b) / dmag; dt1b = dtUb(b) / dmag
            end if

            if (da0 > 0.1_realType) then
                da0b = da1b
            else
                da0b = zero
            end if

            vmagb = -(da0 * da0b + dr1 * dr1b + dt1 * dt1b) / vmag
            tblUpb(7, b) = da0b / vmag
            tblUpb(8, b) = dr1b / vmag
            tblUpb(9, b) = dt1b / vmag
            if (v2 > eps) then
                tblUpb(7, b) = tblUpb(7, b) + (tblUp(7, b) / vmag) * vmagb
                tblUpb(8, b) = tblUpb(8, b) + (tblUp(8, b) / vmag) * vmagb
                tblUpb(9, b) = tblUpb(9, b) + (tblUp(9, b) / vmag) * vmagb
            end if
        end do

        call computePlaneMixedOut_b(mixingPlanes(idx)%downFamID, level, nB, &
                                    mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                    mixingPlanes(idx)%machLimit, useSpatial, tblDnb)
        call computePlaneMixedOut_b(mixingPlanes(idx)%upFamID, level, nB, &
                                    mixingPlanes(idx)%axis, mixingPlanes(idx)%origin, &
                                    mixingPlanes(idx)%machLimit, useSpatial, tblUpb)

        deallocate (tblUp, tblUpb, tblDn, tblDnb, rU, rUb, ptU, ptUb, ttU, ttUb, &
                    daU, daUb, drU, drUb, dtU, dtUb, nuU, nuUb, rD, rDb, psD, psDb)
    end subroutine updateSingleMixingPlane_b

    ! =========================================================================
    ! Top-Level TurboBC AD Drivers & Python Seed/Sensitivity Accessors
    ! =========================================================================

    subroutine updateTurboBCs_d(level)
        use turboBCData, only: nRadialInlets, nRadEqOutflows, nMixingPlanes, &
                               radialInlets, radEqOutflows, mixingPlanes
        implicit none
        integer(kind=intType), intent(in) :: level
        integer(kind=intType) :: idx

        do idx = 1, nRadialInlets
            if (radialInlets(idx)%active) call applySingleRadialInlet_lvl_d(idx, level)
        end do
        do idx = 1, nRadEqOutflows
            if (radEqOutflows(idx)%active) call updateSingleRadEq_d(idx, level)
        end do
        do idx = 1, nMixingPlanes
            if (mixingPlanes(idx)%active) call updateSingleMixingPlane_d(idx, level)
        end do
    end subroutine updateTurboBCs_d

    subroutine updateTurboBCs_b(level, useSpatial)
        use turboBCData, only: nRadialInlets, nRadEqOutflows, nMixingPlanes, &
                               radialInlets, radEqOutflows, mixingPlanes
        implicit none
        integer(kind=intType), intent(in) :: level
        logical, intent(in) :: useSpatial
        integer(kind=intType) :: idx

        ! Exact reverse order of updateTurboBCs_steady
        do idx = nMixingPlanes, 1, -1
            if (mixingPlanes(idx)%active) call updateSingleMixingPlane_b(idx, level, useSpatial)
        end do
        do idx = nRadEqOutflows, 1, -1
            if (radEqOutflows(idx)%active) call updateSingleRadEq_b(idx, level, useSpatial)
        end do
        do idx = nRadialInlets, 1, -1
            if (radialInlets(idx)%active) call applySingleRadialInlet_lvl_b(idx, level, useSpatial)
        end do
    end subroutine updateTurboBCs_b

    subroutine setRadEqOutflowPMidSeed(idx, pMidDot)
        use turboBCData, only: radEqOutflows, nRadEqOutflows
        implicit none
        integer(kind=intType), intent(in) :: idx
        real(kind=realType), intent(in) :: pMidDot
        if (idx >= 1 .and. idx <= nRadEqOutflows) then
            radEqOutflows(idx)%pMidSId = pMidDot
        end if
    end subroutine setRadEqOutflowPMidSeed

    subroutine getRadEqOutflowPMidSens(idx, pMidBar)
        use turboBCData, only: radEqOutflows, nRadEqOutflows
        implicit none
        integer(kind=intType), intent(in) :: idx
        real(kind=realType), intent(out) :: pMidBar
        pMidBar = zero
        if (idx >= 1 .and. idx <= nRadEqOutflows) then
            pMidBar = radEqOutflows(idx)%pMidSId
        end if
    end subroutine getRadEqOutflowPMidSens

#endif

end module turboBC_ad
