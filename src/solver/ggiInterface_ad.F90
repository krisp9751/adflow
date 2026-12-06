module ggiInterface_ad
    !
    ! Exact discrete forward (tangent, _d) and reverse (adjoint, _b)
    ! differentiation of GGI supermesh geometry updates, 2-layer halo
    ! exchange, and strictly flux-conservative reciprocal supermesh-facet
    ! inviscid (ALE MUSCL-Roe) + symmetric viscous fluxes.
    !
    use constants
    implicit none

contains

#ifndef USE_COMPLEX

    ! =========================================================================
    ! Face Quad & Outward Area Extraction AD
    ! =========================================================================

    subroutine extractFaceQuadAndSout_d(blk, level, sps, faceID, faceIdx, qOut, qOutd, sOut, sOutd)
        use block, only: flowDoms, flowDomsd
        implicit none

        integer(kind=intType), intent(in) :: blk, level, sps, faceID, faceIdx(3)
        real(kind=realType), intent(out) :: qOut(3, 4), qOutd(3, 4), sOut(3), sOutd(3)

        integer(kind=intType) :: fi, fj, fk

        fi = faceIdx(1); fj = faceIdx(2); fk = faceIdx(3)
        select case (faceID)
        case (iMin)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi, fj,     fk - 1, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi, fj,     fk,     1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi, fj - 1, fk,     1:3)
            sOut = -flowDoms(blk, level, sps)%si(fi, fj, fk, 1:3)

            qOutd(:, 1) = flowDomsd(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3)
            qOutd(:, 2) = flowDomsd(blk, level, sps)%x(fi, fj,     fk - 1, 1:3)
            qOutd(:, 3) = flowDomsd(blk, level, sps)%x(fi, fj,     fk,     1:3)
            qOutd(:, 4) = flowDomsd(blk, level, sps)%x(fi, fj - 1, fk,     1:3)
            sOutd = -flowDomsd(blk, level, sps)%si(fi, fj, fk, 1:3)
        case (iMax)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi, fj,     fk - 1, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi, fj,     fk,     1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi, fj - 1, fk,     1:3)
            sOut = flowDoms(blk, level, sps)%si(fi, fj, fk, 1:3)

            qOutd(:, 1) = flowDomsd(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3)
            qOutd(:, 2) = flowDomsd(blk, level, sps)%x(fi, fj,     fk - 1, 1:3)
            qOutd(:, 3) = flowDomsd(blk, level, sps)%x(fi, fj,     fk,     1:3)
            qOutd(:, 4) = flowDomsd(blk, level, sps)%x(fi, fj - 1, fk,     1:3)
            sOutd = flowDomsd(blk, level, sps)%si(fi, fj, fk, 1:3)
        case (jMin)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi,     fj, fk - 1, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi,     fj, fk,     1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi - 1, fj, fk,     1:3)
            sOut = -flowDoms(blk, level, sps)%sj(fi, fj, fk, 1:3)

            qOutd(:, 1) = flowDomsd(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3)
            qOutd(:, 2) = flowDomsd(blk, level, sps)%x(fi,     fj, fk - 1, 1:3)
            qOutd(:, 3) = flowDomsd(blk, level, sps)%x(fi,     fj, fk,     1:3)
            qOutd(:, 4) = flowDomsd(blk, level, sps)%x(fi - 1, fj, fk,     1:3)
            sOutd = -flowDomsd(blk, level, sps)%sj(fi, fj, fk, 1:3)
        case (jMax)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi,     fj, fk - 1, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi,     fj, fk,     1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi - 1, fj, fk,     1:3)
            sOut = flowDoms(blk, level, sps)%sj(fi, fj, fk, 1:3)

            qOutd(:, 1) = flowDomsd(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3)
            qOutd(:, 2) = flowDomsd(blk, level, sps)%x(fi,     fj, fk - 1, 1:3)
            qOutd(:, 3) = flowDomsd(blk, level, sps)%x(fi,     fj, fk,     1:3)
            qOutd(:, 4) = flowDomsd(blk, level, sps)%x(fi - 1, fj, fk,     1:3)
            sOutd = flowDomsd(blk, level, sps)%sj(fi, fj, fk, 1:3)
        case (kMin)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi,     fj - 1, fk, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi,     fj,     fk, 1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi - 1, fj,     fk, 1:3)
            sOut = -flowDoms(blk, level, sps)%sk(fi, fj, fk, 1:3)

            qOutd(:, 1) = flowDomsd(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3)
            qOutd(:, 2) = flowDomsd(blk, level, sps)%x(fi,     fj - 1, fk, 1:3)
            qOutd(:, 3) = flowDomsd(blk, level, sps)%x(fi,     fj,     fk, 1:3)
            qOutd(:, 4) = flowDomsd(blk, level, sps)%x(fi - 1, fj,     fk, 1:3)
            sOutd = -flowDomsd(blk, level, sps)%sk(fi, fj, fk, 1:3)
        case (kMax)
            qOut(:, 1) = flowDoms(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3)
            qOut(:, 2) = flowDoms(blk, level, sps)%x(fi,     fj - 1, fk, 1:3)
            qOut(:, 3) = flowDoms(blk, level, sps)%x(fi,     fj,     fk, 1:3)
            qOut(:, 4) = flowDoms(blk, level, sps)%x(fi - 1, fj,     fk, 1:3)
            sOut = flowDoms(blk, level, sps)%sk(fi, fj, fk, 1:3)

            qOutd(:, 1) = flowDomsd(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3)
            qOutd(:, 2) = flowDomsd(blk, level, sps)%x(fi,     fj - 1, fk, 1:3)
            qOutd(:, 3) = flowDomsd(blk, level, sps)%x(fi,     fj,     fk, 1:3)
            qOutd(:, 4) = flowDomsd(blk, level, sps)%x(fi - 1, fj,     fk, 1:3)
            sOutd = flowDomsd(blk, level, sps)%sk(fi, fj, fk, 1:3)
        end select
    end subroutine extractFaceQuadAndSout_d

    subroutine extractFaceQuadAndSout_b(blk, level, sps, faceID, faceIdx, qOutb, sOutb)
        use block, only: flowDomsd
        implicit none

        integer(kind=intType), intent(in) :: blk, level, sps, faceID, faceIdx(3)
        real(kind=realType), intent(in) :: qOutb(3, 4), sOutb(3)

        integer(kind=intType) :: fi, fj, fk

        fi = faceIdx(1); fj = faceIdx(2); fk = faceIdx(3)
        select case (faceID)
        case (iMin)
            flowDomsd(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3) + qOutb(:, 1)
            flowDomsd(blk, level, sps)%x(fi, fj,     fk - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi, fj,     fk - 1, 1:3) + qOutb(:, 2)
            flowDomsd(blk, level, sps)%x(fi, fj,     fk,     1:3) = &
                flowDomsd(blk, level, sps)%x(fi, fj,     fk,     1:3) + qOutb(:, 3)
            flowDomsd(blk, level, sps)%x(fi, fj - 1, fk,     1:3) = &
                flowDomsd(blk, level, sps)%x(fi, fj - 1, fk,     1:3) + qOutb(:, 4)
            flowDomsd(blk, level, sps)%si(fi, fj, fk, 1:3) = &
                flowDomsd(blk, level, sps)%si(fi, fj, fk, 1:3) - sOutb
        case (iMax)
            flowDomsd(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi, fj - 1, fk - 1, 1:3) + qOutb(:, 1)
            flowDomsd(blk, level, sps)%x(fi, fj,     fk - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi, fj,     fk - 1, 1:3) + qOutb(:, 2)
            flowDomsd(blk, level, sps)%x(fi, fj,     fk,     1:3) = &
                flowDomsd(blk, level, sps)%x(fi, fj,     fk,     1:3) + qOutb(:, 3)
            flowDomsd(blk, level, sps)%x(fi, fj - 1, fk,     1:3) = &
                flowDomsd(blk, level, sps)%x(fi, fj - 1, fk,     1:3) + qOutb(:, 4)
            flowDomsd(blk, level, sps)%si(fi, fj, fk, 1:3) = &
                flowDomsd(blk, level, sps)%si(fi, fj, fk, 1:3) + sOutb
        case (jMin)
            flowDomsd(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3) + qOutb(:, 1)
            flowDomsd(blk, level, sps)%x(fi,     fj, fk - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi,     fj, fk - 1, 1:3) + qOutb(:, 2)
            flowDomsd(blk, level, sps)%x(fi,     fj, fk,     1:3) = &
                flowDomsd(blk, level, sps)%x(fi,     fj, fk,     1:3) + qOutb(:, 3)
            flowDomsd(blk, level, sps)%x(fi - 1, fj, fk,     1:3) = &
                flowDomsd(blk, level, sps)%x(fi - 1, fj, fk,     1:3) + qOutb(:, 4)
            flowDomsd(blk, level, sps)%sj(fi, fj, fk, 1:3) = &
                flowDomsd(blk, level, sps)%sj(fi, fj, fk, 1:3) - sOutb
        case (jMax)
            flowDomsd(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi - 1, fj, fk - 1, 1:3) + qOutb(:, 1)
            flowDomsd(blk, level, sps)%x(fi,     fj, fk - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi,     fj, fk - 1, 1:3) + qOutb(:, 2)
            flowDomsd(blk, level, sps)%x(fi,     fj, fk,     1:3) = &
                flowDomsd(blk, level, sps)%x(fi,     fj, fk,     1:3) + qOutb(:, 3)
            flowDomsd(blk, level, sps)%x(fi - 1, fj, fk,     1:3) = &
                flowDomsd(blk, level, sps)%x(fi - 1, fj, fk,     1:3) + qOutb(:, 4)
            flowDomsd(blk, level, sps)%sj(fi, fj, fk, 1:3) = &
                flowDomsd(blk, level, sps)%sj(fi, fj, fk, 1:3) + sOutb
        case (kMin)
            flowDomsd(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3) + qOutb(:, 1)
            flowDomsd(blk, level, sps)%x(fi,     fj - 1, fk, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi,     fj - 1, fk, 1:3) + qOutb(:, 2)
            flowDomsd(blk, level, sps)%x(fi,     fj,     fk, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi,     fj,     fk, 1:3) + qOutb(:, 3)
            flowDomsd(blk, level, sps)%x(fi - 1, fj,     fk, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi - 1, fj,     fk, 1:3) + qOutb(:, 4)
            flowDomsd(blk, level, sps)%sk(fi, fj, fk, 1:3) = &
                flowDomsd(blk, level, sps)%sk(fi, fj, fk, 1:3) - sOutb
        case (kMax)
            flowDomsd(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi - 1, fj - 1, fk, 1:3) + qOutb(:, 1)
            flowDomsd(blk, level, sps)%x(fi,     fj - 1, fk, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi,     fj - 1, fk, 1:3) + qOutb(:, 2)
            flowDomsd(blk, level, sps)%x(fi,     fj,     fk, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi,     fj,     fk, 1:3) + qOutb(:, 3)
            flowDomsd(blk, level, sps)%x(fi - 1, fj,     fk, 1:3) = &
                flowDomsd(blk, level, sps)%x(fi - 1, fj,     fk, 1:3) + qOutb(:, 4)
            flowDomsd(blk, level, sps)%sk(fi, fj, fk, 1:3) = &
                flowDomsd(blk, level, sps)%sk(fi, fj, fk, 1:3) + sOutb
        end select
    end subroutine extractFaceQuadAndSout_b

    ! =========================================================================
    ! Tangent Basis & 2D Polygon Clipping AD (for Moving GGI Geometry)
    ! =========================================================================

    subroutine buildTangentBasis_d(q, qd, nVec, nVecd, e1, e1d, e2, e2d)
        implicit none
        real(kind=realType), intent(in) :: q(3, 4), qd(3, 4), nVec(3), nVecd(3)
        real(kind=realType), intent(out) :: e1(3), e1d(3), e2(3), e2d(3)

        real(kind=realType) :: u1(3), u1d(3), v1(3), v1d(3), u2(3), u2d(3), v2(3), v2d(3)
        real(kind=realType) :: n1, n1d, n2, n2d, dot1, dot1d, dot2, dot2d, normE, normEd, e1Raw(3), e1Rawd(3)

        u1 = q(:, 2) - q(:, 1); u1d = qd(:, 2) - qd(:, 1)
        dot1 = dot_product(u1, nVec)
        dot1d = dot_product(u1d, nVec) + dot_product(u1, nVecd)
        v1 = u1 - dot1 * nVec
        v1d = u1d - dot1d * nVec - dot1 * nVecd
        n1 = sqrt(sum(v1**2))

        u2 = q(:, 4) - q(:, 1); u2d = qd(:, 4) - qd(:, 1)
        dot2 = dot_product(u2, nVec)
        dot2d = dot_product(u2d, nVec) + dot_product(u2, nVecd)
        v2 = u2 - dot2 * nVec
        v2d = u2d - dot2d * nVec - dot2 * nVecd
        n2 = sqrt(sum(v2**2))

        if (n1 >= n2 .and. n1 > 1.0e-30_realType) then
            n1d = dot_product(v1, v1d) / n1
            e1 = v1 / n1
            e1d = (v1d - e1 * n1d) / n1
        else if (n2 > 1.0e-30_realType) then
            n2d = dot_product(v2, v2d) / n2
            e1 = v2 / n2
            e1d = (v2d - e1 * n2d) / n2
        else
            if (abs(nVec(1)) < 0.9_realType) then
                e1Raw = (/one, zero, zero/) - nVec(1) * nVec
                e1Rawd = -nVecd(1) * nVec - nVec(1) * nVecd
            else
                e1Raw = (/zero, one, zero/) - nVec(2) * nVec
                e1Rawd = -nVecd(2) * nVec - nVec(2) * nVecd
            end if
            normE = sqrt(max(sum(e1Raw**2), 1.0e-30_realType))
            if (sum(e1Raw**2) > 1.0e-30_realType) then
                normEd = dot_product(e1Raw, e1Rawd) / normE
            else
                normEd = zero
            end if
            e1 = e1Raw / normE
            e1d = (e1Rawd - e1 * normEd) / normE
        end if

        e2(1) = nVec(2) * e1(3) - nVec(3) * e1(2)
        e2(2) = nVec(3) * e1(1) - nVec(1) * e1(3)
        e2(3) = nVec(1) * e1(2) - nVec(2) * e1(1)

        e2d(1) = nVecd(2) * e1(3) + nVec(2) * e1d(3) - nVecd(3) * e1(2) - nVec(3) * e1d(2)
        e2d(2) = nVecd(3) * e1(1) + nVec(3) * e1d(1) - nVecd(1) * e1(3) - nVec(1) * e1d(3)
        e2d(3) = nVecd(1) * e1(2) + nVec(1) * e1d(2) - nVecd(2) * e1(1) - nVec(2) * e1d(1)
    end subroutine buildTangentBasis_d

    subroutine buildTangentBasis_b(q, qb, nVec, nVecb, e1b_in, e2b_in)
        implicit none
        real(kind=realType), intent(in) :: q(3, 4), nVec(3), e1b_in(3), e2b_in(3)
        real(kind=realType), intent(inout) :: qb(3, 4), nVecb(3)

        real(kind=realType) :: u1(3), v1(3), u2(3), v2(3), n1, n2, dot1, dot2
        real(kind=realType) :: e1(3), e1Raw(3), normE
        real(kind=realType) :: e1b(3), e2b(3), vb(3), ub(3), dotb, e1Rawb(3)
        integer(kind=intType) :: branch

        ! Forward recompute
        u1 = q(:, 2) - q(:, 1); dot1 = dot_product(u1, nVec); v1 = u1 - dot1 * nVec; n1 = sqrt(sum(v1**2))
        u2 = q(:, 4) - q(:, 1); dot2 = dot_product(u2, nVec); v2 = u2 - dot2 * nVec; n2 = sqrt(sum(v2**2))
        if (n1 >= n2 .and. n1 > 1.0e-30_realType) then
            branch = 1
            e1 = v1 / n1
        else if (n2 > 1.0e-30_realType) then
            branch = 2
            e1 = v2 / n2
        else if (abs(nVec(1)) < 0.9_realType) then
            branch = 3
            e1Raw = (/one, zero, zero/) - nVec(1) * nVec
            normE = sqrt(max(sum(e1Raw**2), 1.0e-30_realType))
            e1 = e1Raw / normE
        else
            branch = 4
            e1Raw = (/zero, one, zero/) - nVec(2) * nVec
            normE = sqrt(max(sum(e1Raw**2), 1.0e-30_realType))
            e1 = e1Raw / normE
        end if

        ! Reverse pass: e2 = nVec x e1
        e1b = e1b_in
        e2b = e2b_in
        nVecb(1) = nVecb(1) + e1(2) * e2b(3) - e1(3) * e2b(2)
        nVecb(2) = nVecb(2) + e1(3) * e2b(1) - e1(1) * e2b(3)
        nVecb(3) = nVecb(3) + e1(1) * e2b(2) - e1(2) * e2b(1)
        e1b(1) = e1b(1) + nVec(3) * e2b(2) - nVec(2) * e2b(3)
        e1b(2) = e1b(2) + nVec(1) * e2b(3) - nVec(3) * e2b(1)
        e1b(3) = e1b(3) + nVec(2) * e2b(1) - nVec(1) * e2b(2)

        select case (branch)
        case (1)
            vb = (e1b - dot_product(e1, e1b) * e1) / n1
            dotb = -dot_product(nVec, vb)
            nVecb = nVecb - dot1 * vb + dotb * u1
            ub = vb + dotb * nVec
            qb(:, 2) = qb(:, 2) + ub
            qb(:, 1) = qb(:, 1) - ub
        case (2)
            vb = (e1b - dot_product(e1, e1b) * e1) / n2
            dotb = -dot_product(nVec, vb)
            nVecb = nVecb - dot2 * vb + dotb * u2
            ub = vb + dotb * nVec
            qb(:, 4) = qb(:, 4) + ub
            qb(:, 1) = qb(:, 1) - ub
        case (3)
            if (sum(e1Raw**2) > 1.0e-30_realType) then
                e1Rawb = (e1b - dot_product(e1, e1b) * e1) / normE
            else
                e1Rawb = e1b / normE
            end if
            nVecb(1) = nVecb(1) - dot_product(nVec, e1Rawb)
            nVecb = nVecb - nVec(1) * e1Rawb
        case (4)
            if (sum(e1Raw**2) > 1.0e-30_realType) then
                e1Rawb = (e1b - dot_product(e1, e1b) * e1) / normE
            else
                e1Rawb = e1b / normE
            end if
            nVecb(2) = nVecb(2) - dot_product(nVec, e1Rawb)
            nVecb = nVecb - nVec(2) * e1Rawb
        end select
    end subroutine buildTangentBasis_b

    subroutine clipTriangleAreaAndCentroid2D_d(clipTri, clipTrid, subjTri, subjTrid, &
                                               area, aread, cent, centd)
        implicit none
        real(kind=realType), intent(in) :: clipTri(2, 3), clipTrid(2, 3), subjTri(2, 3), subjTrid(2, 3)
        real(kind=realType), intent(out) :: area, aread, cent(2), centd(2)

        real(kind=realType) :: poly(2, 12), polyd(2, 12), outPoly(2, 12), outPolyd(2, 12)
        real(kind=realType) :: ax, ay, bx, by, ex, ey, s1, s2, t, p1(2), p2(2), cr, sig2, cx, cy
        real(kind=realType) :: axd, ayd, bxd, byd, exd, eyd, s1d, s2d, td, p1d(2), p2d(2), crd, sig2d, cxd, cyd
        real(kind=realType) :: invDen
        integer(kind=intType) :: nPoly, nOut, e, i, nxt

        nPoly = 3
        poly(:, 1:3) = subjTri(:, 1:3)
        polyd(:, 1:3) = subjTrid(:, 1:3)

        do e = 1, 3
            if (nPoly == 0) exit
            ax = clipTri(1, e); ay = clipTri(2, e)
            axd = clipTrid(1, e); ayd = clipTrid(2, e)
            nxt = mod(e, 3) + 1
            bx = clipTri(1, nxt); by = clipTri(2, nxt)
            bxd = clipTrid(1, nxt); byd = clipTrid(2, nxt)
            ex = bx - ax; ey = by - ay
            exd = bxd - axd; eyd = byd - ayd

            nOut = 0
            do i = 1, nPoly
                p1 = poly(:, i); p1d = polyd(:, i)
                nxt = mod(i, nPoly) + 1
                p2 = poly(:, nxt); p2d = polyd(:, nxt)
                s1 = ex * (p1(2) - ay) - ey * (p1(1) - ax)
                s1d = exd * (p1(2) - ay) + ex * (p1d(2) - ayd) - eyd * (p1(1) - ax) - ey * (p1d(1) - axd)
                s2 = ex * (p2(2) - ay) - ey * (p2(1) - ax)
                s2d = exd * (p2(2) - ay) + ex * (p2d(2) - ayd) - eyd * (p2(1) - ax) - ey * (p2d(1) - axd)

                if (s1 >= zero) then
                    nOut = nOut + 1
                    outPoly(:, nOut) = p1
                    outPolyd(:, nOut) = p1d
                    if (s2 < zero) then
                        invDen = one / (s1 - s2)
                        t = s1 * invDen
                        td = (s1d * (s1 - s2) - s1 * (s1d - s2d)) * invDen * invDen
                        nOut = nOut + 1
                        outPoly(:, nOut) = p1 + t * (p2 - p1)
                        outPolyd(:, nOut) = p1d + td * (p2 - p1) + t * (p2d - p1d)
                    end if
                else if (s2 >= zero) then
                    invDen = one / (s1 - s2)
                    t = s1 * invDen
                    td = (s1d * (s1 - s2) - s1 * (s1d - s2d)) * invDen * invDen
                    nOut = nOut + 1
                    outPoly(:, nOut) = p1 + t * (p2 - p1)
                    outPolyd(:, nOut) = p1d + td * (p2 - p1) + t * (p2d - p1d)
                end if
            end do
            nPoly = nOut
            if (nPoly > 0) then
                poly(:, 1:nPoly) = outPoly(:, 1:nPoly)
                polyd(:, 1:nPoly) = outPolyd(:, 1:nPoly)
            end if
        end do

        area = zero; aread = zero
        cent = zero; centd = zero
        if (nPoly >= 3) then
            sig2 = zero; sig2d = zero
            cx = zero; cxd = zero
            cy = zero; cyd = zero
            do i = 1, nPoly
                nxt = mod(i, nPoly) + 1
                cr = poly(1, i) * poly(2, nxt) - poly(2, i) * poly(1, nxt)
                crd = polyd(1, i) * poly(2, nxt) + poly(1, i) * polyd(2, nxt) &
                    - polyd(2, i) * poly(1, nxt) - poly(2, i) * polyd(1, nxt)
                sig2 = sig2 + cr
                sig2d = sig2d + crd
                cx = cx + (poly(1, i) + poly(1, nxt)) * cr
                cxd = cxd + (polyd(1, i) + polyd(1, nxt)) * cr + (poly(1, i) + poly(1, nxt)) * crd
                cy = cy + (poly(2, i) + poly(2, nxt)) * cr
                cyd = cyd + (polyd(2, i) + polyd(2, nxt)) * cr + (poly(2, i) + poly(2, nxt)) * crd
            end do
            area = half * abs(sig2)
            if (sig2 > zero) then
                aread = half * sig2d
            else if (sig2 < zero) then
                aread = -half * sig2d
            end if
            if (abs(sig2) > 1.0e-30_realType) then
                cent(1) = cx / (three * sig2)
                cent(2) = cy / (three * sig2)
                centd(1) = (cxd - three * cent(1) * sig2d) / (three * sig2)
                centd(2) = (cyd - three * cent(2) * sig2d) / (three * sig2)
            end if
        end if
    end subroutine clipTriangleAreaAndCentroid2D_d

    subroutine clipTriangleAreaAndCentroid2D_b(clipTri, clipTrib, subjTri, subjTrib, &
                                               areab, centb)
        implicit none
        real(kind=realType), intent(in) :: clipTri(2, 3), subjTri(2, 3), areab, centb(2)
        real(kind=realType), intent(inout) :: clipTrib(2, 3), subjTrib(2, 3)

        real(kind=realType) :: polyHist(2, 12, 0:3), s1Hist(12, 3), s2Hist(12, 3)
        integer(kind=intType) :: nPolyHist(0:3), caseHist(12, 3), out1Hist(12, 3), out2Hist(12, 3)
        real(kind=realType) :: polyb(2, 12), outPolyb(2, 12)
        real(kind=realType) :: ax, ay, bx, by, ex, ey, s1, s2, t, p1(2), p2(2), cr, sig2, cx, cy
        real(kind=realType) :: axb, ayb, bxb, byb, exb, eyb, s1b, s2b, tb, p1b(2), p2b(2)
        real(kind=realType) :: crb, sig2b, cxb, cyb, invDen, vOutb(2), cent(2)
        integer(kind=intType) :: nPoly, nOut, e, i, nxt, eNxt, nEdgesDone

        ! Forward pass with compact history tape
        nPolyHist(0) = 3
        polyHist(:, 1:3, 0) = subjTri(:, 1:3)
        nEdgesDone = 0

        do e = 1, 3
            nPoly = nPolyHist(e - 1)
            if (nPoly == 0) exit
            nEdgesDone = e
            ax = clipTri(1, e); ay = clipTri(2, e)
            eNxt = mod(e, 3) + 1
            bx = clipTri(1, eNxt); by = clipTri(2, eNxt)
            ex = bx - ax; ey = by - ay

            nOut = 0
            do i = 1, nPoly
                p1 = polyHist(:, i, e - 1)
                nxt = mod(i, nPoly) + 1
                p2 = polyHist(:, nxt, e - 1)
                s1 = ex * (p1(2) - ay) - ey * (p1(1) - ax)
                s2 = ex * (p2(2) - ay) - ey * (p2(1) - ax)
                s1Hist(i, e) = s1
                s2Hist(i, e) = s2
                caseHist(i, e) = 0
                out1Hist(i, e) = 0
                out2Hist(i, e) = 0

                if (s1 >= zero) then
                    nOut = nOut + 1
                    polyHist(:, nOut, e) = p1
                    out1Hist(i, e) = nOut
                    if (s2 < zero) then
                        t = s1 / (s1 - s2)
                        nOut = nOut + 1
                        polyHist(:, nOut, e) = p1 + t * (p2 - p1)
                        out2Hist(i, e) = nOut
                        caseHist(i, e) = 2
                    else
                        caseHist(i, e) = 1
                    end if
                else if (s2 >= zero) then
                    t = s1 / (s1 - s2)
                    nOut = nOut + 1
                    polyHist(:, nOut, e) = p1 + t * (p2 - p1)
                    out2Hist(i, e) = nOut
                    caseHist(i, e) = 3
                end if
            end do
            nPolyHist(e) = nOut
        end do

        if (nEdgesDone < 3) return
        nPoly = nPolyHist(3)
        if (nPoly < 3) return

        ! Forward shoelace
        sig2 = zero; cx = zero; cy = zero
        do i = 1, nPoly
            nxt = mod(i, nPoly) + 1
            cr = polyHist(1, i, 3) * polyHist(2, nxt, 3) - polyHist(2, i, 3) * polyHist(1, nxt, 3)
            sig2 = sig2 + cr
            cx = cx + (polyHist(1, i, 3) + polyHist(1, nxt, 3)) * cr
            cy = cy + (polyHist(2, i, 3) + polyHist(2, nxt, 3)) * cr
        end do

        ! Reverse shoelace
        sig2b = zero; cxb = zero; cyb = zero
        if (abs(sig2) > 1.0e-30_realType) then
            cent(1) = cx / (three * sig2)
            cent(2) = cy / (three * sig2)
            cxb = centb(1) / (three * sig2)
            cyb = centb(2) / (three * sig2)
            sig2b = sig2b - (cent(1) * centb(1) + cent(2) * centb(2)) / sig2
        end if
        if (sig2 > zero) then
            sig2b = sig2b + half * areab
        else if (sig2 < zero) then
            sig2b = sig2b - half * areab
        end if

        polyb = zero
        do i = nPoly, 1, -1
            nxt = mod(i, nPoly) + 1
            cr = polyHist(1, i, 3) * polyHist(2, nxt, 3) - polyHist(2, i, 3) * polyHist(1, nxt, 3)
            crb = sig2b + (polyHist(1, i, 3) + polyHist(1, nxt, 3)) * cxb &
                        + (polyHist(2, i, 3) + polyHist(2, nxt, 3)) * cyb
            polyb(1, i) = polyb(1, i) + cr * cxb + polyHist(2, nxt, 3) * crb
            polyb(1, nxt) = polyb(1, nxt) + cr * cxb - polyHist(2, i, 3) * crb
            polyb(2, i) = polyb(2, i) + cr * cyb - polyHist(1, nxt, 3) * crb
            polyb(2, nxt) = polyb(2, nxt) + cr * cyb + polyHist(1, i, 3) * crb
        end do

        ! Reverse Sutherland-Hodgman edges e = 3, 2, 1
        do e = 3, 1, -1
            nPoly = nPolyHist(e - 1)
            outPolyb(:, 1:nPolyHist(e)) = polyb(:, 1:nPolyHist(e))
            polyb(:, 1:nPoly) = zero

            ax = clipTri(1, e); ay = clipTri(2, e)
            eNxt = mod(e, 3) + 1
            bx = clipTri(1, eNxt); by = clipTri(2, eNxt)
            ex = bx - ax; ey = by - ay
            axb = zero; ayb = zero; exb = zero; eyb = zero

            do i = nPoly, 1, -1
                if (caseHist(i, e) == 0) cycle
                p1 = polyHist(:, i, e - 1)
                nxt = mod(i, nPoly) + 1
                p2 = polyHist(:, nxt, e - 1)
                p1b = zero; p2b = zero; s1b = zero; s2b = zero

                if (caseHist(i, e) == 2 .or. caseHist(i, e) == 3) then
                    s1 = s1Hist(i, e); s2 = s2Hist(i, e)
                    invDen = one / (s1 - s2)
                    t = s1 * invDen
                    vOutb = outPolyb(:, out2Hist(i, e))
                    p1b = p1b + (one - t) * vOutb
                    p2b = p2b + t * vOutb
                    tb = dot_product(p2 - p1, vOutb)
                    s1b = s1b - tb * s2 * invDen * invDen
                    s2b = s2b + tb * s1 * invDen * invDen

                    ! Reverse s2 = ex*(p2(2)-ay) - ey*(p2(1)-ax)
                    exb = exb + (p2(2) - ay) * s2b
                    p2b(2) = p2b(2) + ex * s2b
                    ayb = ayb - ex * s2b
                    eyb = eyb - (p2(1) - ax) * s2b
                    p2b(1) = p2b(1) - ey * s2b
                    axb = axb + ey * s2b

                    ! Reverse s1 = ex*(p1(2)-ay) - ey*(p1(1)-ax)
                    exb = exb + (p1(2) - ay) * s1b
                    p1b(2) = p1b(2) + ex * s1b
                    ayb = ayb - ex * s1b
                    eyb = eyb - (p1(1) - ax) * s1b
                    p1b(1) = p1b(1) - ey * s1b
                    axb = axb + ey * s1b
                end if

                if (caseHist(i, e) == 1 .or. caseHist(i, e) == 2) then
                    p1b = p1b + outPolyb(:, out1Hist(i, e))
                end if

                polyb(:, i) = polyb(:, i) + p1b
                polyb(:, nxt) = polyb(:, nxt) + p2b
            end do

            bxb = exb; byb = eyb
            axb = axb - exb; ayb = ayb - eyb
            clipTrib(1, e) = clipTrib(1, e) + axb
            clipTrib(2, e) = clipTrib(2, e) + ayb
            clipTrib(1, eNxt) = clipTrib(1, eNxt) + bxb
            clipTrib(2, eNxt) = clipTrib(2, eNxt) + byb
        end do

        subjTrib(:, 1:3) = subjTrib(:, 1:3) + polyb(:, 1:3)
    end subroutine clipTriangleAreaAndCentroid2D_b

    subroutine ensureCCW2D_d(tri, trid)
        implicit none
        real(kind=realType), intent(inout) :: tri(2, 3), trid(2, 3)
        real(kind=realType) :: cross, tmp(2)
        cross = (tri(1, 2) - tri(1, 1)) * (tri(2, 3) - tri(2, 1)) - &
                (tri(2, 2) - tri(2, 1)) * (tri(1, 3) - tri(1, 1))
        if (cross < zero) then
            tmp = tri(:, 2); tri(:, 2) = tri(:, 3); tri(:, 3) = tmp
            tmp = trid(:, 2); trid(:, 2) = trid(:, 3); trid(:, 3) = tmp
        end if
    end subroutine ensureCCW2D_d

    subroutine quadOverlap2DPoints_d(pR, pRd, pD, pDd, totalArea, totalAread, cent2D, cent2Dd)
        implicit none
        real(kind=realType), intent(in) :: pR(2, 4), pRd(2, 4), pD(2, 4), pDd(2, 4)
        real(kind=realType), intent(out) :: totalArea, totalAread, cent2D(2), cent2Dd(2)

        real(kind=realType) :: tR(2, 3), tRd(2, 3), tD(2, 3), tDd(2, 3)
        real(kind=realType) :: aTri, aTrid, cTri(2), cTrid(2), mom(2), momd(2)
        integer(kind=intType) :: itR, itD
        integer(kind=intType), parameter :: triIdx(3, 2) = reshape((/1, 2, 3, 1, 3, 4/), (/3, 2/))

        totalArea = zero; totalAread = zero
        mom = zero; momd = zero
        do itR = 1, 2
            tR(:, 1) = pR(:, triIdx(1, itR)); tRd(:, 1) = pRd(:, triIdx(1, itR))
            tR(:, 2) = pR(:, triIdx(2, itR)); tRd(:, 2) = pRd(:, triIdx(2, itR))
            tR(:, 3) = pR(:, triIdx(3, itR)); tRd(:, 3) = pRd(:, triIdx(3, itR))
            call ensureCCW2D_d(tR, tRd)
            do itD = 1, 2
                tD(:, 1) = pD(:, triIdx(1, itD)); tDd(:, 1) = pDd(:, triIdx(1, itD))
                tD(:, 2) = pD(:, triIdx(2, itD)); tDd(:, 2) = pDd(:, triIdx(2, itD))
                tD(:, 3) = pD(:, triIdx(3, itD)); tDd(:, 3) = pDd(:, triIdx(3, itD))
                call ensureCCW2D_d(tD, tDd)
                call clipTriangleAreaAndCentroid2D_d(tR, tRd, tD, tDd, aTri, aTrid, cTri, cTrid)
                if (aTri > zero) then
                    totalArea = totalArea + aTri
                    totalAread = totalAread + aTrid
                    mom = mom + aTri * cTri
                    momd = momd + aTrid * cTri + aTri * cTrid
                end if
            end do
        end do
        if (totalArea > 1.0e-30_realType) then
            cent2D = mom / totalArea
            cent2Dd = (momd - cent2D * totalAread) / totalArea
        else
            cent2D = zero
            cent2Dd = zero
        end if
    end subroutine quadOverlap2DPoints_d

    subroutine quadOverlap2DPoints_b(pR, pRb, pD, pDb, totalAreab, cent2Db)
        use ggiInterface, only: clipTriangleAreaAndCentroid2D
        implicit none
        real(kind=realType), intent(in) :: pR(2, 4), pD(2, 4), totalAreab, cent2Db(2)
        real(kind=realType), intent(inout) :: pRb(2, 4), pDb(2, 4)

        real(kind=realType) :: tR(2, 3), tD(2, 3), tRb(2, 3), tDb(2, 3)
        real(kind=realType) :: aTri(2, 2), cTri(2, 2, 2), totalArea, mom(2), cent2D(2)
        real(kind=realType) :: totAb, momb(2), aTrib, cTrib(2), cross, tmp(2)
        logical :: swapR(2), swapD(2)
        integer(kind=intType) :: itR, itD
        integer(kind=intType), parameter :: triIdx(3, 2) = reshape((/1, 2, 3, 1, 3, 4/), (/3, 2/))

        ! Forward pass over 2x2 triangles
        totalArea = zero; mom = zero
        do itR = 1, 2
            tR(:, 1) = pR(:, triIdx(1, itR))
            tR(:, 2) = pR(:, triIdx(2, itR))
            tR(:, 3) = pR(:, triIdx(3, itR))
            cross = (tR(1, 2) - tR(1, 1)) * (tR(2, 3) - tR(2, 1)) - &
                    (tR(2, 2) - tR(2, 1)) * (tR(1, 3) - tR(1, 1))
            swapR(itR) = (cross < zero)
            if (swapR(itR)) then
                tmp = tR(:, 2); tR(:, 2) = tR(:, 3); tR(:, 3) = tmp
            end if
            do itD = 1, 2
                tD(:, 1) = pD(:, triIdx(1, itD))
                tD(:, 2) = pD(:, triIdx(2, itD))
                tD(:, 3) = pD(:, triIdx(3, itD))
                cross = (tD(1, 2) - tD(1, 1)) * (tD(2, 3) - tD(2, 1)) - &
                        (tD(2, 2) - tD(2, 1)) * (tD(1, 3) - tD(1, 1))
                swapD(itD) = (cross < zero)
                if (swapD(itD)) then
                    tmp = tD(:, 2); tD(:, 2) = tD(:, 3); tD(:, 3) = tmp
                end if
                call clipTriangleAreaAndCentroid2D(tR, tD, aTri(itR, itD), cTri(:, itR, itD))
                if (aTri(itR, itD) > zero) then
                    totalArea = totalArea + aTri(itR, itD)
                    mom = mom + aTri(itR, itD) * cTri(:, itR, itD)
                end if
            end do
        end do

        totAb = totalAreab
        momb = zero
        if (totalArea > 1.0e-30_realType) then
            cent2D = mom / totalArea
            momb = cent2Db / totalArea
            totAb = totAb - dot_product(cent2D, cent2Db) / totalArea
        end if

        do itR = 1, 2
            tR(:, 1) = pR(:, triIdx(1, itR))
            tR(:, 2) = pR(:, triIdx(2, itR))
            tR(:, 3) = pR(:, triIdx(3, itR))
            if (swapR(itR)) then
                tmp = tR(:, 2); tR(:, 2) = tR(:, 3); tR(:, 3) = tmp
            end if
            tRb = zero
            do itD = 1, 2
                if (aTri(itR, itD) <= zero) cycle
                tD(:, 1) = pD(:, triIdx(1, itD))
                tD(:, 2) = pD(:, triIdx(2, itD))
                tD(:, 3) = pD(:, triIdx(3, itD))
                if (swapD(itD)) then
                    tmp = tD(:, 2); tD(:, 2) = tD(:, 3); tD(:, 3) = tmp
                end if
                aTrib = totAb + dot_product(cTri(:, itR, itD), momb)
                cTrib = aTri(itR, itD) * momb
                tDb = zero
                call clipTriangleAreaAndCentroid2D_b(tR, tRb, tD, tDb, aTrib, cTrib)
                if (swapD(itD)) then
                    tmp = tDb(:, 2); tDb(:, 2) = tDb(:, 3); tDb(:, 3) = tmp
                end if
                pDb(:, triIdx(1, itD)) = pDb(:, triIdx(1, itD)) + tDb(:, 1)
                pDb(:, triIdx(2, itD)) = pDb(:, triIdx(2, itD)) + tDb(:, 2)
                pDb(:, triIdx(3, itD)) = pDb(:, triIdx(3, itD)) + tDb(:, 3)
            end do
            if (swapR(itR)) then
                tmp = tRb(:, 2); tRb(:, 2) = tRb(:, 3); tRb(:, 3) = tmp
            end if
            pRb(:, triIdx(1, itR)) = pRb(:, triIdx(1, itR)) + tRb(:, 1)
            pRb(:, triIdx(2, itR)) = pRb(:, triIdx(2, itR)) + tRb(:, 2)
            pRb(:, triIdx(3, itR)) = pRb(:, triIdx(3, itR)) + tRb(:, 3)
        end do
    end subroutine quadOverlap2DPoints_b

    subroutine evalCanonical2DFacetGeom_d(qR, qRd, sR, sRd, qD, qDd, sD, sDd, &
                                          flipped, facPer, rotAngles, cRot, tVec, &
                                          facS, facSd, facX, facXd, areaOv, areaOvd)
        use ggiInterface, only: buildInverseRotMatrix
        implicit none

        real(kind=realType), intent(in) :: qR(3, 4), qRd(3, 4), sR(3), sRd(3)
        real(kind=realType), intent(in) :: qD(3, 4), qDd(3, 4), sD(3), sDd(3)
        logical, intent(in) :: flipped, facPer
        real(kind=realType), intent(in) :: rotAngles(3), cRot(3), tVec(3)
        real(kind=realType), intent(out) :: facS(3), facSd(3), facX(3), facXd(3), areaOv, areaOvd

        integer(kind=intType) :: i
        real(kind=realType) :: qA(3, 4), qAd(3, 4), qB(3, 4), qBd(3, 4), qBt(3, 4), qBtd(3, 4)
        real(kind=realType) :: sA(3), sAd(3), sB(3), sBd(3), sBt(3), sBtd(3)
        real(kind=realType) :: areaA, areaAd, areaB, areaBd
        real(kind=realType) :: nA(3), nAd(3), nBt(3), nBtd(3), nABraw(3), nABrawd(3), normN, normNd, nAB(3), nABd(3)
        real(kind=realType) :: cA(3), cAd(3), cBt(3), cBtd(3), dc(3), dcd(3), dcDotN, dcDotNd
        real(kind=realType) :: e1(3), e1d(3), e2(3), e2d(3), cent2D(2), cent2Dd(2)
        real(kind=realType) :: xAB(3), xABd(3), sAB(3), sABd(3), Rba(3, 3), Rab(3, 3)
        real(kind=realType) :: angNorm, axHat(3), rel(3), reld(3), rVec(3), rVecd(3)
        real(kind=realType) :: zA, zAd, rA, rAd, erA(3), erAd(3), etA(3), etAd(3)
        real(kind=realType) :: nDotEt, nDotEtd, cosTh, cosThd, denom, denomd
        real(kind=realType) :: dz, dzd, dr, drd, numDth, numDthd, dth, dthd
        real(kind=realType) :: pA2(2, 4), pA2d(2, 4), pB2(2, 4), pB2d(2, 4), areaMerid, areaMeridd
        logical :: useMerid

        facS = zero; facSd = zero; facX = zero; facXd = zero; areaOv = zero; areaOvd = zero

        if (.not. flipped) then
            qA = qR; qAd = qRd; sA = sR; sAd = sRd
            qB = qD; qBd = qDd; sB = sD; sBd = sDd
        else
            qA = qD; qAd = qDd; sA = sD; sAd = sDd
            qB = qR; qBd = qRd; sB = sR; sBd = sRd
        end if

        if (facPer) then
            call buildInverseRotMatrix(rotAngles, Rba)
            do i = 1, 4
                qBt(:, i) = cRot + matmul(Rba, qB(:, i) - cRot - tVec)
                qBtd(:, i) = matmul(Rba, qBd(:, i))
            end do
            sBt = matmul(Rba, sB)
            sBtd = matmul(Rba, sBd)
        else
            Rba = zero; Rba(1, 1) = one; Rba(2, 2) = one; Rba(3, 3) = one
            qBt = qB; qBtd = qBd
            sBt = sB; sBtd = sBd
        end if

        areaA = sqrt(sum(sA**2))
        areaB = sqrt(sum(sBt**2))
        if (areaA <= 1.0e-30_realType .or. areaB <= 1.0e-30_realType) return
        areaAd = dot_product(sA, sAd) / areaA
        areaBd = dot_product(sBt, sBtd) / areaB

        nA = sA / areaA; nAd = (sAd - nA * areaAd) / areaA
        nBt = sBt / areaB; nBtd = (sBtd - nBt * areaBd) / areaB

        nABraw = nA - nBt; nABrawd = nAd - nBtd
        normN = sqrt(sum(nABraw**2))
        if (normN <= 1.0e-20_realType) return
        normNd = dot_product(nABraw, nABrawd) / normN
        nAB = nABraw / normN; nABd = (nABrawd - nAB * normNd) / normN

        cA = fourth * (qA(:, 1) + qA(:, 2) + qA(:, 3) + qA(:, 4))
        cAd = fourth * (qAd(:, 1) + qAd(:, 2) + qAd(:, 3) + qAd(:, 4))
        cBt = fourth * (qBt(:, 1) + qBt(:, 2) + qBt(:, 3) + qBt(:, 4))
        cBtd = fourth * (qBtd(:, 1) + qBtd(:, 2) + qBtd(:, 3) + qBtd(:, 4))

        useMerid = .false.
        if (facPer) then
            angNorm = sqrt(sum(rotAngles**2))
            if (angNorm > 1.0e-12_realType) then
                axHat = rotAngles / angNorm
                rel = cA - cRot; reld = cAd
                zA = dot_product(rel, axHat); zAd = dot_product(reld, axHat)
                rVec = rel - zA * axHat; rVecd = reld - zAd * axHat
                rA = sqrt(sum(rVec**2))
                if (rA > 1.0e-10_realType) then
                    rAd = dot_product(rVec, rVecd) / rA
                    erA = rVec / rA; erAd = (rVecd - erA * rAd) / rA
                    etA(1) = axHat(2) * erA(3) - axHat(3) * erA(2)
                    etA(2) = axHat(3) * erA(1) - axHat(1) * erA(3)
                    etA(3) = axHat(1) * erA(2) - axHat(2) * erA(1)
                    etAd(1) = axHat(2) * erAd(3) - axHat(3) * erAd(2)
                    etAd(2) = axHat(3) * erAd(1) - axHat(1) * erAd(3)
                    etAd(3) = axHat(1) * erAd(2) - axHat(2) * erAd(1)
                    nDotEt = dot_product(nAB, etA)
                    nDotEtd = dot_product(nABd, etA) + dot_product(nAB, etAd)
                    cosTh = abs(nDotEt)
                    if (cosTh > 0.25_realType) then
                        useMerid = .true.
                        if (nDotEt >= zero) then
                            cosThd = nDotEtd
                        else
                            cosThd = -nDotEtd
                        end if
                    end if
                end if
            end if
        end if

        dc = cBt - cA; dcd = cBtd - cAd
        dcDotN = dot_product(dc, nAB)
        dcDotNd = dot_product(dcd, nAB) + dot_product(dc, nABd)

        if (useMerid) then
            do i = 1, 4
                rel = qA(:, i) - cRot; reld = qAd(:, i)
                pA2(1, i) = dot_product(rel, axHat)
                pA2d(1, i) = dot_product(reld, axHat)
                rVec = rel - pA2(1, i) * axHat
                rVecd = reld - pA2d(1, i) * axHat
                pA2(2, i) = sqrt(sum(rVec**2))
                if (pA2(2, i) > 1.0e-30_realType) then
                    pA2d(2, i) = dot_product(rVec, rVecd) / pA2(2, i)
                else
                    pA2d(2, i) = zero
                end if

                rel = qBt(:, i) - cRot; reld = qBtd(:, i)
                pB2(1, i) = dot_product(rel, axHat)
                pB2d(1, i) = dot_product(reld, axHat)
                rVec = rel - pB2(1, i) * axHat
                rVecd = reld - pB2d(1, i) * axHat
                pB2(2, i) = sqrt(sum(rVec**2))
                if (pB2(2, i) > 1.0e-30_realType) then
                    pB2d(2, i) = dot_product(rVec, rVecd) / pB2(2, i)
                else
                    pB2d(2, i) = zero
                end if
            end do
            call quadOverlap2DPoints_d(pA2, pA2d, pB2, pB2d, areaMerid, areaMeridd, cent2D, cent2Dd)
            areaOv = areaMerid / cosTh
            areaOvd = (areaMeridd - areaOv * cosThd) / cosTh
            sAB = areaOv * nAB
            sABd = areaOvd * nAB + areaOv * nABd

            dz = cent2D(1) - zA; dzd = cent2Dd(1) - zAd
            dr = cent2D(2) - rA; drd = cent2Dd(2) - rAd
            numDth = -(dz * dot_product(nAB, axHat) + dr * dot_product(nAB, erA))
            numDthd = -(dzd * dot_product(nAB, axHat) + dz * dot_product(nABd, axHat) &
                      + drd * dot_product(nAB, erA) + dr * (dot_product(nABd, erA) + dot_product(nAB, erAd)))
            denom = nDotEt ! cosTh > 0.25 guarantees sign(max(cosTh, 0.25), nDotEt) == nDotEt
            denomd = nDotEtd
            dth = numDth / denom
            dthd = (numDthd - dth * denomd) / denom
            xAB = cA + dz * axHat + dr * erA + dth * etA + half * dcDotN * nAB
            xABd = cAd + dzd * axHat + drd * erA + dr * erAd + dthd * etA + dth * etAd &
                 + half * (dcDotNd * nAB + dcDotN * nABd)
        else
            call buildTangentBasis_d(qA, qAd, nAB, nABd, e1, e1d, e2, e2d)
            do i = 1, 4
                rel = qA(:, i) - cA; reld = qAd(:, i) - cAd
                pA2(1, i) = dot_product(rel, e1)
                pA2d(1, i) = dot_product(reld, e1) + dot_product(rel, e1d)
                pA2(2, i) = dot_product(rel, e2)
                pA2d(2, i) = dot_product(reld, e2) + dot_product(rel, e2d)

                rel = qBt(:, i) - cA; reld = qBtd(:, i) - cAd
                pB2(1, i) = dot_product(rel, e1)
                pB2d(1, i) = dot_product(reld, e1) + dot_product(rel, e1d)
                pB2(2, i) = dot_product(rel, e2)
                pB2d(2, i) = dot_product(reld, e2) + dot_product(rel, e2d)
            end do
            call quadOverlap2DPoints_d(pA2, pA2d, pB2, pB2d, areaOv, areaOvd, cent2D, cent2Dd)
            sAB = areaOv * nAB
            sABd = areaOvd * nAB + areaOv * nABd
            xAB = cA + cent2D(1) * e1 + cent2D(2) * e2 + half * dcDotN * nAB
            xABd = cAd + cent2Dd(1) * e1 + cent2D(1) * e1d + cent2Dd(2) * e2 + cent2D(2) * e2d &
                 + half * (dcDotNd * nAB + dcDotN * nABd)
        end if

        if (.not. flipped) then
            facS = sAB; facSd = sABd
            facX = xAB; facXd = xABd
        else
            Rab = transpose(Rba)
            facS = -matmul(Rab, sAB)
            facSd = -matmul(Rab, sABd)
            if (facPer) then
                facX = cRot + tVec + matmul(Rab, xAB - cRot)
                facXd = matmul(Rab, xABd)
            else
                facX = xAB
                facXd = xABd
            end if
        end if
    end subroutine evalCanonical2DFacetGeom_d

    subroutine evalCanonical2DFacetGeom_b(qR, qRb, sR, sRb, qD, qDb, sD, sDb, &
                                          flipped, facPer, rotAngles, cRot, tVec, &
                                          facSb, facXb, areaOvb_in)
        use ggiInterface, only: buildInverseRotMatrix, buildTangentBasis, quadOverlap2DPoints
        implicit none

        real(kind=realType), intent(in) :: qR(3, 4), sR(3), qD(3, 4), sD(3)
        real(kind=realType), intent(inout) :: qRb(3, 4), sRb(3), qDb(3, 4), sDb(3)
        logical, intent(in) :: flipped, facPer
        real(kind=realType), intent(in) :: rotAngles(3), cRot(3), tVec(3)
        real(kind=realType), intent(in) :: facSb(3), facXb(3), areaOvb_in

        integer(kind=intType) :: i
        real(kind=realType) :: qA(3, 4), qB(3, 4), qBt(3, 4), sA(3), sB(3), sBt(3)
        real(kind=realType) :: areaA, areaB, nA(3), nBt(3), nABraw(3), normN, nAB(3)
        real(kind=realType) :: cA(3), cBt(3), dc(3), dcDotN
        real(kind=realType) :: e1(3), e2(3), cent2D(2), areaOv, areaMerid
        real(kind=realType) :: Rba(3, 3), R_ab(3, 3), angNorm, axHat(3)
        real(kind=realType) :: relC(3), rVecC(3), zA, rA, erA(3), etA(3), nDotEt, cosTh
        real(kind=realType) :: dz, dr, numDth, dth, pA2(2, 4), pB2(2, 4), rel(3), rVec(3)
        real(kind=realType) :: sABb(3), xABb(3), areaOvb, nABb(3), cAb(3), cBtb(3), dcDotNb, dcb(3)
        real(kind=realType) :: dzb, drb, dthb, erAb(3), etAb(3), numDthb, nDotEtb, cosThb
        real(kind=realType) :: areaMeridb, cent2Db(2), zAb, rA_b, rVecb(3), relb(3)
        real(kind=realType) :: pA2b(2, 4), pB2b(2, 4), e1b(3), e2b(3)
        real(kind=realType) :: qAb(3, 4), qBtb(3, 4), qBb(3, 4), sAb(3), sBtb(3), sBb(3)
        real(kind=realType) :: nABrawb(3), nA_b(3), nBtb(3)
        logical :: useMerid

        ! Forward recompute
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
            qBt = qB; sBt = sB
        end if

        areaA = sqrt(sum(sA**2))
        areaB = sqrt(sum(sBt**2))
        if (areaA <= 1.0e-30_realType .or. areaB <= 1.0e-30_realType) return
        nA = sA / areaA
        nBt = sBt / areaB
        nABraw = nA - nBt
        normN = sqrt(sum(nABraw**2))
        if (normN <= 1.0e-20_realType) return
        nAB = nABraw / normN

        cA = fourth * (qA(:, 1) + qA(:, 2) + qA(:, 3) + qA(:, 4))
        cBt = fourth * (qBt(:, 1) + qBt(:, 2) + qBt(:, 3) + qBt(:, 4))
        dc = cBt - cA
        dcDotN = dot_product(dc, nAB)

        useMerid = .false.
        if (facPer) then
            angNorm = sqrt(sum(rotAngles**2))
            if (angNorm > 1.0e-12_realType) then
                axHat = rotAngles / angNorm
                relC = cA - cRot
                zA = dot_product(relC, axHat)
                rVecC = relC - zA * axHat
                rA = sqrt(sum(rVecC**2))
                if (rA > 1.0e-10_realType) then
                    erA = rVecC / rA
                    etA(1) = axHat(2) * erA(3) - axHat(3) * erA(2)
                    etA(2) = axHat(3) * erA(1) - axHat(1) * erA(3)
                    etA(3) = axHat(1) * erA(2) - axHat(2) * erA(1)
                    nDotEt = dot_product(nAB, etA)
                    cosTh = abs(nDotEt)
                    if (cosTh > 0.25_realType) useMerid = .true.
                end if
            end if
        end if

        ! Reverse unflip
        if (.not. flipped) then
            sABb = facSb
            xABb = facXb
        else
            R_ab = transpose(Rba)
            sABb = -matmul(Rba, facSb) ! transpose(R_ab) == Rba
            if (facPer) then
                xABb = matmul(Rba, facXb)
            else
                xABb = facXb
            end if
        end if

        qAb = zero; qBtb = zero; nABb = zero; cAb = zero; cBtb = zero
        areaOvb = areaOvb_in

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
            dz = cent2D(1) - zA
            dr = cent2D(2) - rA
            numDth = -(dz * dot_product(nAB, axHat) + dr * dot_product(nAB, erA))
            dth = numDth / nDotEt

            ! Reverse xAB = cA + dz*axHat + dr*erA + dth*etA + 0.5*dcDotN*nAB
            cAb = cAb + xABb
            dzb = dot_product(axHat, xABb)
            drb = dot_product(erA, xABb)
            erAb = dr * xABb
            dthb = dot_product(etA, xABb)
            etAb = dth * xABb
            dcDotNb = half * dot_product(nAB, xABb)
            nABb = nABb + half * dcDotN * xABb

            ! Reverse dth = numDth / nDotEt
            numDthb = dthb / nDotEt
            nDotEtb = -dth * dthb / nDotEt
            dzb = dzb - dot_product(nAB, axHat) * numDthb
            nABb = nABb - dz * axHat * numDthb
            drb = drb - dot_product(nAB, erA) * numDthb
            nABb = nABb - dr * erA * numDthb
            erAb = erAb - dr * nAB * numDthb

            cent2Db(1) = dzb; zAb = -dzb
            cent2Db(2) = drb; rA_b = -drb

            ! Reverse sAB = areaOv * nAB
            areaOvb = areaOvb + dot_product(nAB, sABb)
            nABb = nABb + areaOv * sABb

            ! Reverse areaOv = areaMerid / cosTh
            areaMeridb = areaOvb / cosTh
            cosThb = -areaOv * areaOvb / cosTh

            ! Reverse quadOverlap2DPoints
            pA2b = zero; pB2b = zero
            call quadOverlap2DPoints_b(pA2, pA2b, pB2, pB2b, areaMeridb, cent2Db)

            do i = 1, 4
                rel = qBt(:, i) - cRot
                rVec = rel - pB2(1, i) * axHat
                if (pB2(2, i) > 1.0e-30_realType) then
                    rVecb = (pB2b(2, i) / pB2(2, i)) * rVec
                else
                    rVecb = zero
                end if
                relb = rVecb + (pB2b(1, i) - dot_product(axHat, rVecb)) * axHat
                qBtb(:, i) = qBtb(:, i) + relb

                rel = qA(:, i) - cRot
                rVec = rel - pA2(1, i) * axHat
                if (pA2(2, i) > 1.0e-30_realType) then
                    rVecb = (pA2b(2, i) / pA2(2, i)) * rVec
                else
                    rVecb = zero
                end if
                relb = rVecb + (pA2b(1, i) - dot_product(axHat, rVecb)) * axHat
                qAb(:, i) = qAb(:, i) + relb
            end do

            ! Reverse cosTh = abs(nDotEt), nDotEt = dot(nAB, etA)
            if (nDotEt >= zero) then
                nDotEtb = nDotEtb + cosThb
            else
                nDotEtb = nDotEtb - cosThb
            end if
            nABb = nABb + nDotEtb * etA
            etAb = etAb + nDotEtb * nAB

            ! Reverse etA = axHat x erA
            erAb(1) = erAb(1) + axHat(3) * etAb(2) - axHat(2) * etAb(3)
            erAb(2) = erAb(2) + axHat(1) * etAb(3) - axHat(3) * etAb(1)
            erAb(3) = erAb(3) + axHat(2) * etAb(1) - axHat(1) * etAb(2)

            ! Reverse erA = rVecC / rA, rA = |rVecC|, rVecC = relC - zA*axHat
            rA_b = rA_b - dot_product(erA, erAb) / rA
            rVecb = erAb / rA + (rA_b / rA) * rVecC
            zAb = zAb - dot_product(axHat, rVecb)
            cAb = cAb + rVecb + zAb * axHat
        else
            call buildTangentBasis(qA, nAB, e1, e2)
            do i = 1, 4
                rel = qA(:, i) - cA
                pA2(1, i) = dot_product(rel, e1); pA2(2, i) = dot_product(rel, e2)
                rel = qBt(:, i) - cA
                pB2(1, i) = dot_product(rel, e1); pB2(2, i) = dot_product(rel, e2)
            end do
            call quadOverlap2DPoints(pA2, pB2, areaOv, cent2D)

            ! Reverse xAB = cA + cent2D(1)*e1 + cent2D(2)*e2 + 0.5*dcDotN*nAB
            cAb = cAb + xABb
            cent2Db(1) = dot_product(e1, xABb)
            cent2Db(2) = dot_product(e2, xABb)
            e1b = cent2D(1) * xABb
            e2b = cent2D(2) * xABb
            dcDotNb = half * dot_product(nAB, xABb)
            nABb = nABb + half * dcDotN * xABb

            ! Reverse sAB = areaOv * nAB
            areaOvb = areaOvb + dot_product(nAB, sABb)
            nABb = nABb + areaOv * sABb

            pA2b = zero; pB2b = zero
            call quadOverlap2DPoints_b(pA2, pA2b, pB2, pB2b, areaOvb, cent2Db)

            do i = 1, 4
                rel = qBt(:, i) - cA
                relb = pB2b(1, i) * e1 + pB2b(2, i) * e2
                e1b = e1b + pB2b(1, i) * rel
                e2b = e2b + pB2b(2, i) * rel
                qBtb(:, i) = qBtb(:, i) + relb
                cAb = cAb - relb

                rel = qA(:, i) - cA
                relb = pA2b(1, i) * e1 + pA2b(2, i) * e2
                e1b = e1b + pA2b(1, i) * rel
                e2b = e2b + pA2b(2, i) * rel
                qAb(:, i) = qAb(:, i) + relb
                cAb = cAb - relb
            end do

            call buildTangentBasis_b(qA, qAb, nAB, nABb, e1b, e2b)
        end if

        ! Reverse dcDotN = dot(cBt - cA, nAB)
        dcb = dcDotNb * nAB
        nABb = nABb + dcDotNb * dc
        cBtb = cBtb + dcb
        cAb = cAb - dcb

        ! Reverse cA, cBt
        do i = 1, 4
            qAb(:, i) = qAb(:, i) + fourth * cAb
            qBtb(:, i) = qBtb(:, i) + fourth * cBtb
        end do

        ! Reverse nAB = (nA - nBt) / normN
        nABrawb = (nABb - dot_product(nAB, nABb) * nAB) / normN
        nA_b = nABrawb
        nBtb = -nABrawb
        sAb = (nA_b - dot_product(nA, nA_b) * nA) / areaA
        sBtb = (nBtb - dot_product(nBt, nBtb) * nBt) / areaB

        ! Reverse periodic transform
        if (facPer) then
            R_ab = transpose(Rba)
            do i = 1, 4
                qBb(:, i) = matmul(R_ab, qBtb(:, i))
            end do
            sBb = matmul(R_ab, sBtb)
        else
            qBb = qBtb
            sBb = sBtb
        end if

        if (.not. flipped) then
            qRb = qRb + qAb; sRb = sRb + sAb
            qDb = qDb + qBb; sDb = sDb + sBb
        else
            qDb = qDb + qAb; sDb = sDb + sAb
            qRb = qRb + qBb; sRb = sRb + sBb
        end if
    end subroutine evalCanonical2DFacetGeom_b

    ! =========================================================================
    ! Parallel GGI Geometry Update AD (Forward & Reverse)
    ! =========================================================================

    subroutine updateGGIGeometry_d(level)
        use communication, only: adflow_comm_world, myID, nProc
        use ggiCommData, only: ggiLevels, ggiInitialized, allocGGIDeriv, zeroGGIDeriv
        implicit none

        integer(kind=intType), intent(in) :: level

        integer, parameter :: nGeom = 30 ! 15 primal (qD(12), sD(3)) + 15 tangent (qDd(12), sDd(3))
        integer :: ierr, nReq, p
        integer, allocatable :: reqs(:), statuses(:, :)
        integer(kind=intType) :: u, f, m, s, off, slot, i1, i2, j1, nFac
        real(kind=realType), allocatable :: sendBuf(:), recvBuf(:), areaLoc(:), areaLocd(:)
        real(kind=realType) :: qR(3, 4), qRd(3, 4), sR(3), sRd(3)
        real(kind=realType) :: qD(3, 4), qDd(3, 4), sD(3), sDd(3)
        real(kind=realType) :: facS(3), facSd(3), facX(3), facXd(3), areaOv, areaOvd
        real(kind=realType) :: sumFacS(3), sumFacSd(3), sumFacA, sumFacAd, wt

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return

        call allocGGIDeriv(level)
        call zeroGGIDeriv(level)

        allocate (sendBuf(max(1_intType, nGeom * ggiLevels(level)%nSendSlots)), &
                  recvBuf(max(1_intType, nGeom * ggiLevels(level)%nRecvSlots)), &
                  reqs(2 * nProc), statuses(MPI_STATUS_SIZE, 2 * nProc))

        do u = 1, ggiLevels(level)%nSendSlots
            call extractFaceQuadAndSout_d(ggiLevels(level)%sendBlock(u), level, 1_intType, &
                                          ggiLevels(level)%sendFaceID(u), &
                                          ggiLevels(level)%sendFaceIdx(:, u), qD, qDd, sD, sDd)
            off = nGeom * (u - 1)
            sendBuf(off + 1:off + 12) = reshape(qD, (/12/))
            sendBuf(off + 13:off + 15) = sD
            sendBuf(off + 16:off + 27) = reshape(qDd, (/12/))
            sendBuf(off + 28:off + 30) = sDd
        end do

        nReq = 0
        do p = 0, nProc - 1
            if (p == myID) cycle
            if (ggiLevels(level)%recvCounts(p) > 0) then
                nReq = nReq + 1
                call mpi_irecv(recvBuf(nGeom * ggiLevels(level)%recvDispls(p) + 1), &
                               int(nGeom * ggiLevels(level)%recvCounts(p)), adflow_real, &
                               p, 7310 + level, ADflow_comm_world, reqs(nReq), ierr)
            end if
        end do
        do p = 0, nProc - 1
            if (p == myID) cycle
            if (ggiLevels(level)%sendCounts(p) > 0) then
                nReq = nReq + 1
                call mpi_isend(sendBuf(nGeom * ggiLevels(level)%sendDispls(p) + 1), &
                               int(nGeom * ggiLevels(level)%sendCounts(p)), adflow_real, &
                               p, 7310 + level, ADflow_comm_world, reqs(nReq), ierr)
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

        do f = 1, ggiLevels(level)%nRecvFaces
            call extractFaceQuadAndSout_d(ggiLevels(level)%recvBlock(f), level, 1_intType, &
                                          ggiLevels(level)%recvFaceID(f), &
                                          ggiLevels(level)%recvFaceIdx(:, f), qR, qRd, sR, sRd)
            ggiLevels(level)%recvFaceCenter(:, f) = fourth * (qR(:, 1) + qR(:, 2) + qR(:, 3) + qR(:, 4))
            ggiLevels(level)%recvFaceCenterd(:, f) = fourth * (qRd(:, 1) + qRd(:, 2) + qRd(:, 3) + qRd(:, 4))

            nFac = ggiLevels(level)%facetEnd(f) - ggiLevels(level)%facetStart(f) + 1
            sumFacS = zero; sumFacSd = zero
            sumFacA = zero; sumFacAd = zero
            if (nFac > 0) then
                allocate (areaLoc(nFac), areaLocd(nFac))
                do m = ggiLevels(level)%facetStart(f), ggiLevels(level)%facetEnd(f)
                    slot = ggiLevels(level)%facetRecvSlot(m)
                    off = nGeom * (slot - 1)
                    qD = reshape(recvBuf(off + 1:off + 12), (/3, 4/))
                    sD = recvBuf(off + 13:off + 15)
                    qDd = reshape(recvBuf(off + 16:off + 27), (/3, 4/))
                    sDd = recvBuf(off + 28:off + 30)

                    call evalCanonical2DFacetGeom_d(qR, qRd, sR, sRd, qD, qDd, sD, sDd, &
                                                    ggiLevels(level)%facetFlipped(m), &
                                                    ggiLevels(level)%facetPeriodic(m), &
                                                    ggiLevels(level)%facetRotAngles(:, m), &
                                                    ggiLevels(level)%facetRotCenter(:, m), &
                                                    ggiLevels(level)%facetTransVec(:, m), &
                                                    facS, facSd, facX, facXd, areaOv, areaOvd)
                    ggiLevels(level)%facetS(:, m) = facS
                    ggiLevels(level)%facetSd(:, m) = facSd
                    ggiLevels(level)%facetX(:, m) = facX
                    ggiLevels(level)%facetXd(:, m) = facXd
                    sumFacS = sumFacS + facS
                    sumFacSd = sumFacSd + facSd
                    sumFacA = sumFacA + areaOv
                    sumFacAd = sumFacAd + areaOvd
                    areaLoc(m - ggiLevels(level)%facetStart(f) + 1) = areaOv
                    areaLocd(m - ggiLevels(level)%facetStart(f) + 1) = areaOvd
                end do
                if (ggiLevels(level)%recvHasFacets(f) .and. sumFacA > 1.0e-30_realType) then
                    do m = 1, nFac
                        s = ggiLevels(level)%stencilStart(f) + m - 1
                        wt = areaLoc(m) / sumFacA
                        ggiLevels(level)%stencilWeight(s) = wt
                        ggiLevels(level)%stencilWeightd(s) = (areaLocd(m) - wt * sumFacAd) / sumFacA
                    end do
                end if
                deallocate (areaLoc, areaLocd)
            end if
            ggiLevels(level)%recvResidualS(:, f) = sR - sumFacS
            ggiLevels(level)%recvResidualSd(:, f) = sRd - sumFacSd
        end do

        deallocate (sendBuf, recvBuf, reqs, statuses)
    end subroutine updateGGIGeometry_d

    subroutine updateGGIGeometry_b(level)
        use communication, only: adflow_comm_world, myID, nProc
        use ggiCommData, only: ggiLevels, ggiInitialized, zeroGGIDeriv
        use ggiInterface, only: extractFaceQuadAndSout, evalCanonical2DFacetGeom
        implicit none

        integer(kind=intType), intent(in) :: level

        integer, parameter :: nGeom = 15
        integer :: ierr, nReq, p
        integer, allocatable :: reqs(:), statuses(:, :)
        integer(kind=intType) :: u, f, m, s, off, slot, i1, i2, j1, nFac, locIdx
        real(kind=realType), allocatable :: sendBuf(:), recvBuf(:), recvBufb(:), sendBufb(:), areaLoc(:), areaLocb(:)
        real(kind=realType) :: qR(3, 4), sR(3), qD(3, 4), sD(3)
        real(kind=realType) :: qRb(3, 4), sRb(3), qDb(3, 4), sDb(3)
        real(kind=realType) :: facS(3), facX(3), areaOv, sumFacA, sumFacAb
        real(kind=realType) :: facSb(3), facXb(3), resSb(3), cRb(3), wt, wtb

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return
        if (.not. ggiLevels(level)%derivAllocated) return

        allocate (sendBuf(max(1_intType, nGeom * ggiLevels(level)%nSendSlots)), &
                  recvBuf(max(1_intType, nGeom * ggiLevels(level)%nRecvSlots)), &
                  recvBufb(max(1_intType, nGeom * ggiLevels(level)%nRecvSlots)), &
                  sendBufb(max(1_intType, nGeom * ggiLevels(level)%nSendSlots)), &
                  reqs(2 * nProc), statuses(MPI_STATUS_SIZE, 2 * nProc))

        ! 1. Forward exchange of primal donor (qD, sD)
        do u = 1, ggiLevels(level)%nSendSlots
            call extractFaceQuadAndSout(ggiLevels(level)%sendBlock(u), level, 1_intType, &
                                        ggiLevels(level)%sendFaceID(u), &
                                        ggiLevels(level)%sendFaceIdx(:, u), qD, sD)
            off = nGeom * (u - 1)
            sendBuf(off + 1:off + 12) = reshape(qD, (/12/))
            sendBuf(off + 13:off + 15) = sD
        end do

        nReq = 0
        do p = 0, nProc - 1
            if (p == myID) cycle
            if (ggiLevels(level)%recvCounts(p) > 0) then
                nReq = nReq + 1
                call mpi_irecv(recvBuf(nGeom * ggiLevels(level)%recvDispls(p) + 1), &
                               int(nGeom * ggiLevels(level)%recvCounts(p)), adflow_real, &
                               p, 7320 + level, ADflow_comm_world, reqs(nReq), ierr)
            end if
        end do
        do p = 0, nProc - 1
            if (p == myID) cycle
            if (ggiLevels(level)%sendCounts(p) > 0) then
                nReq = nReq + 1
                call mpi_isend(sendBuf(nGeom * ggiLevels(level)%sendDispls(p) + 1), &
                               int(nGeom * ggiLevels(level)%sendCounts(p)), adflow_real, &
                               p, 7320 + level, ADflow_comm_world, reqs(nReq), ierr)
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

        ! 2. Local reverse pass accumulating into (qRb, sRb) and recvBufb (qDb, sDb)
        recvBufb = zero
        do f = 1, ggiLevels(level)%nRecvFaces
            call extractFaceQuadAndSout(ggiLevels(level)%recvBlock(f), level, 1_intType, &
                                        ggiLevels(level)%recvFaceID(f), &
                                        ggiLevels(level)%recvFaceIdx(:, f), qR, sR)
            qRb = zero; sRb = zero

            ! Reverse recvFaceCenter = 0.25 * sum(qR)
            cRb = ggiLevels(level)%recvFaceCenterd(:, f)
            do i1 = 1, 4
                qRb(:, i1) = qRb(:, i1) + fourth * cRb
            end do

            ! Reverse recvResidualS = sR - sum(facetS)
            resSb = ggiLevels(level)%recvResidualSd(:, f)
            sRb = sRb + resSb

            nFac = ggiLevels(level)%facetEnd(f) - ggiLevels(level)%facetStart(f) + 1
            if (nFac > 0) then
                allocate (areaLoc(nFac), areaLocb(nFac))
                sumFacA = zero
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
                    locIdx = m - ggiLevels(level)%facetStart(f) + 1
                    areaLoc(locIdx) = areaOv
                    sumFacA = sumFacA + areaOv
                end do

                areaLocb = zero
                if (ggiLevels(level)%recvHasFacets(f) .and. sumFacA > 1.0e-30_realType) then
                    sumFacAb = zero
                    do locIdx = 1, nFac
                        s = ggiLevels(level)%stencilStart(f) + locIdx - 1
                        wt = areaLoc(locIdx) / sumFacA
                        wtb = ggiLevels(level)%stencilWeightd(s)
                        areaLocb(locIdx) = areaLocb(locIdx) + wtb / sumFacA
                        sumFacAb = sumFacAb - wt * wtb / sumFacA
                    end do
                    areaLocb = areaLocb + sumFacAb
                end if

                do m = ggiLevels(level)%facetStart(f), ggiLevels(level)%facetEnd(f)
                    locIdx = m - ggiLevels(level)%facetStart(f) + 1
                    slot = ggiLevels(level)%facetRecvSlot(m)
                    off = nGeom * (slot - 1)
                    qD = reshape(recvBuf(off + 1:off + 12), (/3, 4/))
                    sD = recvBuf(off + 13:off + 15)

                    facSb = ggiLevels(level)%facetSd(:, m) - resSb
                    facXb = ggiLevels(level)%facetXd(:, m)
                    qDb = zero; sDb = zero
                    call evalCanonical2DFacetGeom_b(qR, qRb, sR, sRb, qD, qDb, sD, sDb, &
                                                    ggiLevels(level)%facetFlipped(m), &
                                                    ggiLevels(level)%facetPeriodic(m), &
                                                    ggiLevels(level)%facetRotAngles(:, m), &
                                                    ggiLevels(level)%facetRotCenter(:, m), &
                                                    ggiLevels(level)%facetTransVec(:, m), &
                                                    facSb, facXb, areaLocb(locIdx))
                    recvBufb(off + 1:off + 12) = recvBufb(off + 1:off + 12) + reshape(qDb, (/12/))
                    recvBufb(off + 13:off + 15) = recvBufb(off + 13:off + 15) + sDb
                end do
                deallocate (areaLoc, areaLocb)
            end if

            call extractFaceQuadAndSout_b(ggiLevels(level)%recvBlock(f), level, 1_intType, &
                                          ggiLevels(level)%recvFaceID(f), &
                                          ggiLevels(level)%recvFaceIdx(:, f), qRb, sRb)
        end do

        ! 3. Reversed MPI exchange (receivers send recvBufb back to senders' sendBufb)
        sendBufb = zero
        nReq = 0
        do p = 0, nProc - 1
            if (p == myID) cycle
            if (ggiLevels(level)%sendCounts(p) > 0) then
                nReq = nReq + 1
                call mpi_irecv(sendBufb(nGeom * ggiLevels(level)%sendDispls(p) + 1), &
                               int(nGeom * ggiLevels(level)%sendCounts(p)), adflow_real, &
                               p, 7330 + level, ADflow_comm_world, reqs(nReq), ierr)
            end if
        end do
        do p = 0, nProc - 1
            if (p == myID) cycle
            if (ggiLevels(level)%recvCounts(p) > 0) then
                nReq = nReq + 1
                call mpi_isend(recvBufb(nGeom * ggiLevels(level)%recvDispls(p) + 1), &
                               int(nGeom * ggiLevels(level)%recvCounts(p)), adflow_real, &
                               p, 7330 + level, ADflow_comm_world, reqs(nReq), ierr)
            end if
        end do
        if (ggiLevels(level)%sendCounts(myID) > 0) then
            i1 = nGeom * ggiLevels(level)%sendDispls(myID)
            i2 = nGeom * ggiLevels(level)%recvDispls(myID)
            j1 = nGeom * ggiLevels(level)%sendCounts(myID)
            sendBufb(i1 + 1:i1 + j1) = recvBufb(i2 + 1:i2 + j1)
        end if
        if (nReq > 0) then
            call mpi_waitall(nReq, reqs(1:nReq), statuses(:, 1:nReq), ierr)
        end if

        ! 4. Scatter-add donor seeds into flowDomsd%x and %si/%sj/%sk
        do u = 1, ggiLevels(level)%nSendSlots
            off = nGeom * (u - 1)
            qDb = reshape(sendBufb(off + 1:off + 12), (/3, 4/))
            sDb = sendBufb(off + 13:off + 15)
            call extractFaceQuadAndSout_b(ggiLevels(level)%sendBlock(u), level, 1_intType, &
                                          ggiLevels(level)%sendFaceID(u), &
                                          ggiLevels(level)%sendFaceIdx(:, u), qDb, sDb)
        end do

        call zeroGGIDeriv(level)
        deallocate (sendBuf, recvBuf, recvBufb, sendBufb, reqs, statuses)
    end subroutine updateGGIGeometry_b

    ! =========================================================================
    ! 2-Layer GGI Halo Exchange AD (Forward & Reverse)
    ! =========================================================================

    subroutine exchangeGGIHalos_d(level, start, end, commPressure, commVarGamma, &
                                  commLamVis, commEddyVis, nLayers)
        use block, only: flowDoms, flowDomsd
        use communication, only: adflow_comm_world, myID, nProc
        use ggiCommData, only: ggiLevels, ggiInitialized
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use utils, only: getCorrectForK
        implicit none

        integer(kind=intType), intent(in) :: level, start, end, nLayers
        logical, intent(in) :: commPressure, commVarGamma, commLamVis, commEddyVis

        integer :: ierr, nReq, p
        integer, allocatable :: reqs(:), statuses(:, :)
        integer(kind=intType) :: nVarW, nPerLayer, nPerSlot, nBufPerSlot, sps, u, f, s, iv, lyr, idx, slot, off
        integer(kind=intType) :: blk, i1, j1, k1, i2, j2, k2
        integer(kind=intType) :: idxP, idxG, idxL, idxT, idxVx, idxVy, idxVz
        logical :: doRotVel, doRecomputeE, correctForK, hasWtD
        real(kind=realType), allocatable :: sendBuf(:), recvBuf(:)
        real(kind=realType) :: valL(2, 32), valLd(2, 32), wt, wtd, vIn(3), vInd(3), vOut(3), vOutd(3)
        real(kind=realType) :: rho, rhod, vx, vxd, vy, vyd, vz, vzd, u2, u2d, ps, psd, gam, gamd, gm1, gm1d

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
        nBufPerSlot = 2 * nPerSlot ! primal + tangent packed together
        doRotVel = (start <= ivx .and. end >= ivz)
        idxVx = ivx - start + 1
        idxVy = ivy - start + 1
        idxVz = ivz - start + 1
        doRecomputeE = (commPressure .and. start <= irhoE .and. end >= irhoE .and. start <= irho .and. doRotVel)
        correctForK = getCorrectForK()
        hasWtD = ggiLevels(level)%derivAllocated

        allocate (sendBuf(max(1_intType, nBufPerSlot * ggiLevels(level)%nSendSlots)), &
                  recvBuf(max(1_intType, nBufPerSlot * ggiLevels(level)%nRecvSlots)), &
                  reqs(2 * nProc), statuses(MPI_STATUS_SIZE, 2 * nProc))

        spectralLoop: do sps = 1, nTimeIntervalsSpectral

            do u = 1, ggiLevels(level)%nSendSlots
                blk = ggiLevels(level)%sendBlock(u)
                i1 = ggiLevels(level)%sendInt1(1, u)
                j1 = ggiLevels(level)%sendInt1(2, u)
                k1 = ggiLevels(level)%sendInt1(3, u)
                off = nBufPerSlot * (u - 1)

                ! Primal layer 1
                do iv = start, end
                    off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%w(i1, j1, k1, iv)
                end do
                if (commPressure) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%p(i1, j1, k1); end if
                if (commVarGamma) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%gamma(i1, j1, k1); end if
                if (commLamVis) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rlv(i1, j1, k1); end if
                if (commEddyVis) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rev(i1, j1, k1); end if

                if (nLayers >= 2) then
                    i2 = ggiLevels(level)%sendInt2(1, u)
                    j2 = ggiLevels(level)%sendInt2(2, u)
                    k2 = ggiLevels(level)%sendInt2(3, u)
                    do iv = start, end
                        off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%w(i2, j2, k2, iv)
                    end do
                    if (commPressure) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%p(i2, j2, k2); end if
                    if (commVarGamma) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%gamma(i2, j2, k2); end if
                    if (commLamVis) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rlv(i2, j2, k2); end if
                    if (commEddyVis) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rev(i2, j2, k2); end if
                end if

                ! Tangent layer 1
                do iv = start, end
                    off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%w(i1, j1, k1, iv)
                end do
                if (commPressure) then; off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%p(i1, j1, k1); end if
                if (commVarGamma) then; off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%gamma(i1, j1, k1); end if
                if (commLamVis) then; off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%rlv(i1, j1, k1); end if
                if (commEddyVis) then; off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%rev(i1, j1, k1); end if

                if (nLayers >= 2) then
                    do iv = start, end
                        off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%w(i2, j2, k2, iv)
                    end do
                    if (commPressure) then; off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%p(i2, j2, k2); end if
                    if (commVarGamma) then; off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%gamma(i2, j2, k2); end if
                    if (commLamVis) then; off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%rlv(i2, j2, k2); end if
                    if (commEddyVis) then; off = off + 1; sendBuf(off) = flowDomsd(blk, level, sps)%rev(i2, j2, k2); end if
                end if
            end do

            nReq = 0
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%recvCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_irecv(recvBuf(nBufPerSlot * ggiLevels(level)%recvDispls(p) + 1), &
                                   int(nBufPerSlot * ggiLevels(level)%recvCounts(p)), adflow_real, &
                                   p, 7110 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%sendCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_isend(sendBuf(nBufPerSlot * ggiLevels(level)%sendDispls(p) + 1), &
                                   int(nBufPerSlot * ggiLevels(level)%sendCounts(p)), adflow_real, &
                                   p, 7110 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            if (ggiLevels(level)%sendCounts(myID) > 0) then
                i1 = nBufPerSlot * ggiLevels(level)%sendDispls(myID)
                i2 = nBufPerSlot * ggiLevels(level)%recvDispls(myID)
                j1 = nBufPerSlot * ggiLevels(level)%sendCounts(myID)
                recvBuf(i2 + 1:i2 + j1) = sendBuf(i1 + 1:i1 + j1)
            end if
            if (nReq > 0) then
                call mpi_waitall(nReq, reqs(1:nReq), statuses(:, 1:nReq), ierr)
            end if

            do f = 1, ggiLevels(level)%nRecvFaces
                blk = ggiLevels(level)%recvBlock(f)
                valL(1:nLayers, 1:nPerLayer) = zero
                valLd(1:nLayers, 1:nPerLayer) = zero

                do s = ggiLevels(level)%stencilStart(f), ggiLevels(level)%stencilEnd(f)
                    slot = ggiLevels(level)%stencilRecvSlot(s)
                    wt = ggiLevels(level)%stencilWeight(s)
                    if (hasWtD) then
                        wtd = ggiLevels(level)%stencilWeightd(s)
                    else
                        wtd = zero
                    end if
                    off = nBufPerSlot * (slot - 1)
                    do lyr = 1, nLayers
                        idx = off + (lyr - 1) * nPerLayer
                        valL(lyr, 1:nPerLayer) = valL(lyr, 1:nPerLayer) + &
                            wt * recvBuf(idx + 1:idx + nPerLayer)
                        valLd(lyr, 1:nPerLayer) = valLd(lyr, 1:nPerLayer) + &
                            wt * recvBuf(idx + nPerSlot + 1:idx + nPerSlot + nPerLayer) + &
                            wtd * recvBuf(idx + 1:idx + nPerLayer)
                    end do
                end do

                if (doRotVel .and. ggiLevels(level)%recvPeriodic(f)) then
                    do lyr = 1, nLayers
                        vIn = (/valL(lyr, idxVx), valL(lyr, idxVy), valL(lyr, idxVz)/)
                        vInd = (/valLd(lyr, idxVx), valLd(lyr, idxVy), valLd(lyr, idxVz)/)
                        vOut = matmul(ggiLevels(level)%recvRot(:, :, f), vIn)
                        vOutd = matmul(ggiLevels(level)%recvRot(:, :, f), vInd)
                        valL(lyr, idxVx) = vOut(1); valL(lyr, idxVy) = vOut(2); valL(lyr, idxVz) = vOut(3)
                        valLd(lyr, idxVx) = vOutd(1); valLd(lyr, idxVy) = vOutd(2); valLd(lyr, idxVz) = vOutd(3)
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
                        flowDomsd(blk, level, sps)%w(i1, j1, k1, iv) = valLd(lyr, iv - start + 1)
                    end do
                    if (commPressure) then
                        flowDoms(blk, level, sps)%p(i1, j1, k1) = valL(lyr, idxP)
                        flowDomsd(blk, level, sps)%p(i1, j1, k1) = valLd(lyr, idxP)
                    end if
                    if (commVarGamma) then
                        flowDoms(blk, level, sps)%gamma(i1, j1, k1) = valL(lyr, idxG)
                        flowDomsd(blk, level, sps)%gamma(i1, j1, k1) = valLd(lyr, idxG)
                    end if
                    if (commLamVis) then
                        flowDoms(blk, level, sps)%rlv(i1, j1, k1) = valL(lyr, idxL)
                        flowDomsd(blk, level, sps)%rlv(i1, j1, k1) = valLd(lyr, idxL)
                    end if
                    if (commEddyVis) then
                        flowDoms(blk, level, sps)%rev(i1, j1, k1) = valL(lyr, idxT)
                        flowDomsd(blk, level, sps)%rev(i1, j1, k1) = valLd(lyr, idxT)
                    end if

                    if (doRecomputeE) then
                        rho = flowDoms(blk, level, sps)%w(i1, j1, k1, irho)
                        rhod = flowDomsd(blk, level, sps)%w(i1, j1, k1, irho)
                        vx = flowDoms(blk, level, sps)%w(i1, j1, k1, ivx)
                        vxd = flowDomsd(blk, level, sps)%w(i1, j1, k1, ivx)
                        vy = flowDoms(blk, level, sps)%w(i1, j1, k1, ivy)
                        vyd = flowDomsd(blk, level, sps)%w(i1, j1, k1, ivy)
                        vz = flowDoms(blk, level, sps)%w(i1, j1, k1, ivz)
                        vzd = flowDomsd(blk, level, sps)%w(i1, j1, k1, ivz)
                        u2 = vx * vx + vy * vy + vz * vz
                        u2d = two * (vx * vxd + vy * vyd + vz * vzd)
                        ps = flowDoms(blk, level, sps)%p(i1, j1, k1)
                        psd = flowDomsd(blk, level, sps)%p(i1, j1, k1)
                        gam = flowDoms(blk, level, sps)%gamma(i1, j1, k1)
                        gamd = flowDomsd(blk, level, sps)%gamma(i1, j1, k1)
                        if (gam - one > 1.0e-6_realType) then
                            gm1 = gam - one
                            gm1d = gamd
                        else
                            gm1 = 1.0e-6_realType
                            gm1d = zero
                        end if
                        flowDoms(blk, level, sps)%w(i1, j1, k1, irhoE) = ps / gm1 + half * rho * u2
                        flowDomsd(blk, level, sps)%w(i1, j1, k1, irhoE) = &
                            (psd * gm1 - ps * gm1d) / (gm1 * gm1) + half * (rhod * u2 + rho * u2d)
                        if (correctForK) then
                            flowDoms(blk, level, sps)%w(i1, j1, k1, irhoE) = &
                                flowDoms(blk, level, sps)%w(i1, j1, k1, irhoE) + &
                                rho * flowDoms(blk, level, sps)%w(i1, j1, k1, itu1)
                            flowDomsd(blk, level, sps)%w(i1, j1, k1, irhoE) = &
                                flowDomsd(blk, level, sps)%w(i1, j1, k1, irhoE) + &
                                rhod * flowDoms(blk, level, sps)%w(i1, j1, k1, itu1) + &
                                rho * flowDomsd(blk, level, sps)%w(i1, j1, k1, itu1)
                        end if
                    end if
                end do
            end do

        end do spectralLoop

        deallocate (sendBuf, recvBuf, reqs, statuses)
    end subroutine exchangeGGIHalos_d

    subroutine exchangeGGIHalos_b(level, start, end, commPressure, commVarGamma, &
                                  commLamVis, commEddyVis, nLayers, useSpatial)
        use block, only: flowDoms, flowDomsd
        use communication, only: adflow_comm_world, myID, nProc
        use ggiCommData, only: ggiLevels, ggiInitialized
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use utils, only: getCorrectForK
        implicit none

        integer(kind=intType), intent(in) :: level, start, end, nLayers
        logical, intent(in) :: commPressure, commVarGamma, commLamVis, commEddyVis
        logical, intent(in), optional :: useSpatial

        integer :: ierr, nReq, p
        integer, allocatable :: reqs(:), statuses(:, :)
        integer(kind=intType) :: nVarW, nPerLayer, nPerSlot, sps, u, f, s, iv, lyr, idx, slot, off
        integer(kind=intType) :: blk, i1, j1, k1, i2, j2, k2
        integer(kind=intType) :: idxP, idxG, idxL, idxT, idxVx, idxVy, idxVz
        logical :: doRotVel, doRecomputeE, correctForK, doSpatial
        real(kind=realType), allocatable :: sendBuf(:), recvBuf(:), recvBufb(:), sendBufb(:)
        real(kind=realType) :: valLb(2, 32), wt, vOutb(3), vInb(3)
        real(kind=realType) :: rho, vx, vy, vz, u2, ps, gam, gm1, eb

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
        doRecomputeE = (commPressure .and. start <= irhoE .and. end >= irhoE .and. start <= irho .and. doRotVel)
        correctForK = getCorrectForK()

        doSpatial = ggiLevels(level)%derivAllocated
        if (present(useSpatial)) doSpatial = doSpatial .and. useSpatial

        allocate (recvBufb(max(1_intType, nPerSlot * ggiLevels(level)%nRecvSlots)), &
                  sendBufb(max(1_intType, nPerSlot * ggiLevels(level)%nSendSlots)), &
                  reqs(2 * nProc), statuses(MPI_STATUS_SIZE, 2 * nProc))
        if (doSpatial) then
            allocate (sendBuf(max(1_intType, nPerSlot * ggiLevels(level)%nSendSlots)), &
                      recvBuf(max(1_intType, nPerSlot * ggiLevels(level)%nRecvSlots)))
        end if

        spectralLoop: do sps = 1, nTimeIntervalsSpectral

            ! If spatial weights are active, gather primal donor values once for stencilWeightd
            if (doSpatial) then
                do u = 1, ggiLevels(level)%nSendSlots
                    blk = ggiLevels(level)%sendBlock(u)
                    i1 = ggiLevels(level)%sendInt1(1, u)
                    j1 = ggiLevels(level)%sendInt1(2, u)
                    k1 = ggiLevels(level)%sendInt1(3, u)
                    off = nPerSlot * (u - 1)
                    do iv = start, end
                        off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%w(i1, j1, k1, iv)
                    end do
                    if (commPressure) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%p(i1, j1, k1); end if
                    if (commVarGamma) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%gamma(i1, j1, k1); end if
                    if (commLamVis) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rlv(i1, j1, k1); end if
                    if (commEddyVis) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rev(i1, j1, k1); end if
                    if (nLayers >= 2) then
                        i2 = ggiLevels(level)%sendInt2(1, u)
                        j2 = ggiLevels(level)%sendInt2(2, u)
                        k2 = ggiLevels(level)%sendInt2(3, u)
                        do iv = start, end
                            off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%w(i2, j2, k2, iv)
                        end do
                        if (commPressure) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%p(i2, j2, k2); end if
                        if (commVarGamma) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%gamma(i2, j2, k2); end if
                        if (commLamVis) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rlv(i2, j2, k2); end if
                        if (commEddyVis) then; off = off + 1; sendBuf(off) = flowDoms(blk, level, sps)%rev(i2, j2, k2); end if
                    end if
                end do

                nReq = 0
                do p = 0, nProc - 1
                    if (p == myID) cycle
                    if (ggiLevels(level)%recvCounts(p) > 0) then
                        nReq = nReq + 1
                        call mpi_irecv(recvBuf(nPerSlot * ggiLevels(level)%recvDispls(p) + 1), &
                                       int(nPerSlot * ggiLevels(level)%recvCounts(p)), adflow_real, &
                                       p, 7120 + level, ADflow_comm_world, reqs(nReq), ierr)
                    end if
                end do
                do p = 0, nProc - 1
                    if (p == myID) cycle
                    if (ggiLevels(level)%sendCounts(p) > 0) then
                        nReq = nReq + 1
                        call mpi_isend(sendBuf(nPerSlot * ggiLevels(level)%sendDispls(p) + 1), &
                                       int(nPerSlot * ggiLevels(level)%sendCounts(p)), adflow_real, &
                                       p, 7120 + level, ADflow_comm_world, reqs(nReq), ierr)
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
            end if

            recvBufb = zero

            ! 1. Reverse receiver halo write, energy recomputation, velocity rotation, and stencil sum
            do f = 1, ggiLevels(level)%nRecvFaces
                blk = ggiLevels(level)%recvBlock(f)
                valLb(1:nLayers, 1:nPerLayer) = zero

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

                    ! Reverse doRecomputeE (which overwrote w(i1,j1,k1,irhoE))
                    if (doRecomputeE) then
                        eb = flowDomsd(blk, level, sps)%w(i1, j1, k1, irhoE)
                        flowDomsd(blk, level, sps)%w(i1, j1, k1, irhoE) = zero
                        rho = flowDoms(blk, level, sps)%w(i1, j1, k1, irho)
                        vx = flowDoms(blk, level, sps)%w(i1, j1, k1, ivx)
                        vy = flowDoms(blk, level, sps)%w(i1, j1, k1, ivy)
                        vz = flowDoms(blk, level, sps)%w(i1, j1, k1, ivz)
                        u2 = vx * vx + vy * vy + vz * vz
                        ps = flowDoms(blk, level, sps)%p(i1, j1, k1)
                        gam = flowDoms(blk, level, sps)%gamma(i1, j1, k1)
                        gm1 = max(gam - one, 1.0e-6_realType)

                        flowDomsd(blk, level, sps)%p(i1, j1, k1) = &
                            flowDomsd(blk, level, sps)%p(i1, j1, k1) + eb / gm1
                        if (gam - one > 1.0e-6_realType) then
                            flowDomsd(blk, level, sps)%gamma(i1, j1, k1) = &
                                flowDomsd(blk, level, sps)%gamma(i1, j1, k1) - eb * ps / (gm1 * gm1)
                        end if
                        flowDomsd(blk, level, sps)%w(i1, j1, k1, irho) = &
                            flowDomsd(blk, level, sps)%w(i1, j1, k1, irho) + half * u2 * eb
                        flowDomsd(blk, level, sps)%w(i1, j1, k1, ivx) = &
                            flowDomsd(blk, level, sps)%w(i1, j1, k1, ivx) + rho * vx * eb
                        flowDomsd(blk, level, sps)%w(i1, j1, k1, ivy) = &
                            flowDomsd(blk, level, sps)%w(i1, j1, k1, ivy) + rho * vy * eb
                        flowDomsd(blk, level, sps)%w(i1, j1, k1, ivz) = &
                            flowDomsd(blk, level, sps)%w(i1, j1, k1, ivz) + rho * vz * eb
                        if (correctForK) then
                            flowDomsd(blk, level, sps)%w(i1, j1, k1, irho) = &
                                flowDomsd(blk, level, sps)%w(i1, j1, k1, irho) + &
                                flowDoms(blk, level, sps)%w(i1, j1, k1, itu1) * eb
                            flowDomsd(blk, level, sps)%w(i1, j1, k1, itu1) = &
                                flowDomsd(blk, level, sps)%w(i1, j1, k1, itu1) + rho * eb
                        end if
                    end if

                    ! Pull & zero overwritten receiver halo seeds
                    do iv = start, end
                        valLb(lyr, iv - start + 1) = flowDomsd(blk, level, sps)%w(i1, j1, k1, iv)
                        flowDomsd(blk, level, sps)%w(i1, j1, k1, iv) = zero
                    end do
                    if (commPressure) then
                        valLb(lyr, idxP) = flowDomsd(blk, level, sps)%p(i1, j1, k1)
                        flowDomsd(blk, level, sps)%p(i1, j1, k1) = zero
                    end if
                    if (commVarGamma) then
                        valLb(lyr, idxG) = flowDomsd(blk, level, sps)%gamma(i1, j1, k1)
                        flowDomsd(blk, level, sps)%gamma(i1, j1, k1) = zero
                    end if
                    if (commLamVis) then
                        valLb(lyr, idxL) = flowDomsd(blk, level, sps)%rlv(i1, j1, k1)
                        flowDomsd(blk, level, sps)%rlv(i1, j1, k1) = zero
                    end if
                    if (commEddyVis) then
                        valLb(lyr, idxT) = flowDomsd(blk, level, sps)%rev(i1, j1, k1)
                        flowDomsd(blk, level, sps)%rev(i1, j1, k1) = zero
                    end if
                end do

                if (doRotVel .and. ggiLevels(level)%recvPeriodic(f)) then
                    do lyr = 1, nLayers
                        vOutb = (/valLb(lyr, idxVx), valLb(lyr, idxVy), valLb(lyr, idxVz)/)
                        vInb = matmul(transpose(ggiLevels(level)%recvRot(:, :, f)), vOutb)
                        valLb(lyr, idxVx) = vInb(1)
                        valLb(lyr, idxVy) = vInb(2)
                        valLb(lyr, idxVz) = vInb(3)
                    end do
                end if

                do s = ggiLevels(level)%stencilStart(f), ggiLevels(level)%stencilEnd(f)
                    slot = ggiLevels(level)%stencilRecvSlot(s)
                    wt = ggiLevels(level)%stencilWeight(s)
                    off = nPerSlot * (slot - 1)
                    do lyr = 1, nLayers
                        idx = off + (lyr - 1) * nPerLayer
                        recvBufb(idx + 1:idx + nPerLayer) = recvBufb(idx + 1:idx + nPerLayer) + &
                            wt * valLb(lyr, 1:nPerLayer)
                        if (doSpatial) then
                            ggiLevels(level)%stencilWeightd(s) = ggiLevels(level)%stencilWeightd(s) + &
                                dot_product(valLb(lyr, 1:nPerLayer), recvBuf(idx + 1:idx + nPerLayer))
                        end if
                    end do
                end do
            end do

            ! 2. Reversed non-blocking MPI exchange (receivers send recvBufb back to senders)
            sendBufb = zero
            nReq = 0
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%sendCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_irecv(sendBufb(nPerSlot * ggiLevels(level)%sendDispls(p) + 1), &
                                   int(nPerSlot * ggiLevels(level)%sendCounts(p)), adflow_real, &
                                   p, 7130 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%recvCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_isend(recvBufb(nPerSlot * ggiLevels(level)%recvDispls(p) + 1), &
                                   int(nPerSlot * ggiLevels(level)%recvCounts(p)), adflow_real, &
                                   p, 7130 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            if (ggiLevels(level)%sendCounts(myID) > 0) then
                i1 = nPerSlot * ggiLevels(level)%sendDispls(myID)
                i2 = nPerSlot * ggiLevels(level)%recvDispls(myID)
                j1 = nPerSlot * ggiLevels(level)%sendCounts(myID)
                sendBufb(i1 + 1:i1 + j1) = recvBufb(i2 + 1:i2 + j1)
            end if
            if (nReq > 0) then
                call mpi_waitall(nReq, reqs(1:nReq), statuses(:, 1:nReq), ierr)
            end if

            ! 3. Scatter-add adjoint seeds into donor interior cells
            do u = 1, ggiLevels(level)%nSendSlots
                blk = ggiLevels(level)%sendBlock(u)
                i1 = ggiLevels(level)%sendInt1(1, u)
                j1 = ggiLevels(level)%sendInt1(2, u)
                k1 = ggiLevels(level)%sendInt1(3, u)
                off = nPerSlot * (u - 1)

                do iv = start, end
                    off = off + 1
                    flowDomsd(blk, level, sps)%w(i1, j1, k1, iv) = &
                        flowDomsd(blk, level, sps)%w(i1, j1, k1, iv) + sendBufb(off)
                end do
                if (commPressure) then
                    off = off + 1
                    flowDomsd(blk, level, sps)%p(i1, j1, k1) = flowDomsd(blk, level, sps)%p(i1, j1, k1) + sendBufb(off)
                end if
                if (commVarGamma) then
                    off = off + 1
                    flowDomsd(blk, level, sps)%gamma(i1, j1, k1) = flowDomsd(blk, level, sps)%gamma(i1, j1, k1) + sendBufb(off)
                end if
                if (commLamVis) then
                    off = off + 1
                    flowDomsd(blk, level, sps)%rlv(i1, j1, k1) = flowDomsd(blk, level, sps)%rlv(i1, j1, k1) + sendBufb(off)
                end if
                if (commEddyVis) then
                    off = off + 1
                    flowDomsd(blk, level, sps)%rev(i1, j1, k1) = flowDomsd(blk, level, sps)%rev(i1, j1, k1) + sendBufb(off)
                end if

                if (nLayers >= 2) then
                    i2 = ggiLevels(level)%sendInt2(1, u)
                    j2 = ggiLevels(level)%sendInt2(2, u)
                    k2 = ggiLevels(level)%sendInt2(3, u)
                    do iv = start, end
                        off = off + 1
                        flowDomsd(blk, level, sps)%w(i2, j2, k2, iv) = &
                            flowDomsd(blk, level, sps)%w(i2, j2, k2, iv) + sendBufb(off)
                    end do
                    if (commPressure) then
                        off = off + 1
                        flowDomsd(blk, level, sps)%p(i2, j2, k2) = flowDomsd(blk, level, sps)%p(i2, j2, k2) + sendBufb(off)
                    end if
                    if (commVarGamma) then
                        off = off + 1
                        flowDomsd(blk, level, sps)%gamma(i2, j2, k2) = flowDomsd(blk, level, sps)%gamma(i2, j2, k2) + sendBufb(off)
                    end if
                    if (commLamVis) then
                        off = off + 1
                        flowDomsd(blk, level, sps)%rlv(i2, j2, k2) = flowDomsd(blk, level, sps)%rlv(i2, j2, k2) + sendBufb(off)
                    end if
                    if (commEddyVis) then
                        off = off + 1
                        flowDomsd(blk, level, sps)%rev(i2, j2, k2) = flowDomsd(blk, level, sps)%rev(i2, j2, k2) + sendBufb(off)
                    end if
                end if
            end do

        end do spectralLoop

        if (doSpatial) deallocate (sendBuf, recvBuf)
        deallocate (recvBufb, sendBufb, reqs, statuses)
    end subroutine exchangeGGIHalos_b

    ! =========================================================================
    ! Cell Flux State Packing AD (MUSCL Limiter, Centroid, Green-Gauss Gradients)
    ! =========================================================================

    subroutine packCellFluxState_d(blk, level, sps, int1, int2, halo1, useSecondOrder, doVisc, buf, bufd)
        use block, only: flowDoms, flowDomsd
        implicit none

        integer(kind=intType), intent(in) :: blk, level, sps
        integer(kind=intType), intent(in) :: int1(3), int2(3), halo1(3)
        logical, intent(in) :: useSecondOrder, doVisc
        real(kind=realType), intent(out) :: buf(27), bufd(27)

        integer(kind=intType) :: i1, j1, k1, i2, j2, k2, ih, jh, kh, c
        real(kind=realType) :: w1(5), w1d(5), w2(5), w2d(5), wh(5), whd(5), wf(5), wfd(5)
        real(kind=realType) :: d1, d1d, d2, d2d, num, numd, den, dend, ratio, phi, phid
        real(kind=realType) :: rhoS, rhoSd, gam1, gam1d, volC, inv2Vol, inv2Vold
        real(kind=realType) :: sip(3), sim(3), sjp(3), sjm(3), skp(3), skm(3)
        real(kind=realType) :: sipd(3), simd(3), sjpd(3), sjmd(3), skpd(3), skmd(3)
        real(kind=realType) :: aip, aim, ajp, ajm, akp, akm
        real(kind=realType) :: aipd, aimd, ajpd, ajmd, akpd, akmd
        real(kind=realType) :: gSum(3), gSumd(3)

        i1 = int1(1); j1 = int1(2); k1 = int1(3)
        i2 = int2(1); j2 = int2(2); k2 = int2(3)
        ih = halo1(1); jh = halo1(2); kh = halo1(3)

        w1 = (/flowDoms(blk, level, sps)%w(i1, j1, k1, irho), &
               flowDoms(blk, level, sps)%w(i1, j1, k1, ivx), &
               flowDoms(blk, level, sps)%w(i1, j1, k1, ivy), &
               flowDoms(blk, level, sps)%w(i1, j1, k1, ivz), &
               flowDoms(blk, level, sps)%p(i1, j1, k1)/)
        w1d = (/flowDomsd(blk, level, sps)%w(i1, j1, k1, irho), &
                flowDomsd(blk, level, sps)%w(i1, j1, k1, ivx), &
                flowDomsd(blk, level, sps)%w(i1, j1, k1, ivy), &
                flowDomsd(blk, level, sps)%w(i1, j1, k1, ivz), &
                flowDomsd(blk, level, sps)%p(i1, j1, k1)/)

        if (useSecondOrder) then
            w2 = (/flowDoms(blk, level, sps)%w(i2, j2, k2, irho), &
                   flowDoms(blk, level, sps)%w(i2, j2, k2, ivx), &
                   flowDoms(blk, level, sps)%w(i2, j2, k2, ivy), &
                   flowDoms(blk, level, sps)%w(i2, j2, k2, ivz), &
                   flowDoms(blk, level, sps)%p(i2, j2, k2)/)
            w2d = (/flowDomsd(blk, level, sps)%w(i2, j2, k2, irho), &
                    flowDomsd(blk, level, sps)%w(i2, j2, k2, ivx), &
                    flowDomsd(blk, level, sps)%w(i2, j2, k2, ivy), &
                    flowDomsd(blk, level, sps)%w(i2, j2, k2, ivz), &
                    flowDomsd(blk, level, sps)%p(i2, j2, k2)/)

            wh = (/flowDoms(blk, level, sps)%w(ih, jh, kh, irho), &
                   flowDoms(blk, level, sps)%w(ih, jh, kh, ivx), &
                   flowDoms(blk, level, sps)%w(ih, jh, kh, ivy), &
                   flowDoms(blk, level, sps)%w(ih, jh, kh, ivz), &
                   flowDoms(blk, level, sps)%p(ih, jh, kh)/)
            whd = (/flowDomsd(blk, level, sps)%w(ih, jh, kh, irho), &
                    flowDomsd(blk, level, sps)%w(ih, jh, kh, ivx), &
                    flowDomsd(blk, level, sps)%w(ih, jh, kh, ivy), &
                    flowDomsd(blk, level, sps)%w(ih, jh, kh, ivz), &
                    flowDomsd(blk, level, sps)%p(ih, jh, kh)/)

            do c = 1, 5
                d1 = w1(c) - w2(c); d1d = w1d(c) - w2d(c)
                d2 = wh(c) - w1(c); d2d = whd(c) - w1d(c)
                num = two * d1 * d2 + 1.0e-20_realType
                den = d1 * d1 + d2 * d2 + 1.0e-20_realType
                ratio = num / den
                if (ratio > zero) then
                    phi = ratio
                    numd = two * (d1d * d2 + d1 * d2d)
                    dend = two * (d1 * d1d + d2 * d2d)
                    phid = (numd - phi * dend) / den
                else
                    phi = zero
                    phid = zero
                end if
                wf(c) = w1(c) + fourth * phi * (d1 + d2)
                wfd(c) = w1d(c) + fourth * (phid * (d1 + d2) + phi * (d1d + d2d))
            end do
            if (wf(1) <= 0.1_realType * w1(1) .or. wf(5) <= 0.1_realType * w1(5)) then
                wf = w1; wfd = w1d
            end if
        else
            wf = w1; wfd = w1d
        end if

        buf(1:5) = wf; bufd(1:5) = wfd
        gam1 = flowDoms(blk, level, sps)%gamma(i1, j1, k1)
        gam1d = flowDomsd(blk, level, sps)%gamma(i1, j1, k1)
        buf(6) = gam1; bufd(6) = gam1d
        buf(7) = flowDoms(blk, level, sps)%rlv(i1, j1, k1)
        bufd(7) = flowDomsd(blk, level, sps)%rlv(i1, j1, k1)
        buf(8) = flowDoms(blk, level, sps)%rev(i1, j1, k1)
        bufd(8) = flowDomsd(blk, level, sps)%rev(i1, j1, k1)
        buf(9:11) = w1(2:4); bufd(9:11) = w1d(2:4)

        if (w1(1) > 1.0e-20_realType) then
            rhoS = w1(1); rhoSd = w1d(1)
        else
            rhoS = 1.0e-20_realType; rhoSd = zero
        end if
        buf(12) = gam1 * w1(5) / rhoS
        bufd(12) = (gam1d * w1(5) + gam1 * w1d(5) - buf(12) * rhoSd) / rhoS

        buf(13:15) = eighth * ( &
            flowDoms(blk, level, sps)%x(i1 - 1, j1 - 1, k1 - 1, 1:3) + &
            flowDoms(blk, level, sps)%x(i1,     j1 - 1, k1 - 1, 1:3) + &
            flowDoms(blk, level, sps)%x(i1 - 1, j1,     k1 - 1, 1:3) + &
            flowDoms(blk, level, sps)%x(i1,     j1,     k1 - 1, 1:3) + &
            flowDoms(blk, level, sps)%x(i1 - 1, j1 - 1, k1,     1:3) + &
            flowDoms(blk, level, sps)%x(i1,     j1 - 1, k1,     1:3) + &
            flowDoms(blk, level, sps)%x(i1 - 1, j1,     k1,     1:3) + &
            flowDoms(blk, level, sps)%x(i1,     j1,     k1,     1:3))
        bufd(13:15) = eighth * ( &
            flowDomsd(blk, level, sps)%x(i1 - 1, j1 - 1, k1 - 1, 1:3) + &
            flowDomsd(blk, level, sps)%x(i1,     j1 - 1, k1 - 1, 1:3) + &
            flowDomsd(blk, level, sps)%x(i1 - 1, j1,     k1 - 1, 1:3) + &
            flowDomsd(blk, level, sps)%x(i1,     j1,     k1 - 1, 1:3) + &
            flowDomsd(blk, level, sps)%x(i1 - 1, j1 - 1, k1,     1:3) + &
            flowDomsd(blk, level, sps)%x(i1,     j1 - 1, k1,     1:3) + &
            flowDomsd(blk, level, sps)%x(i1 - 1, j1,     k1,     1:3) + &
            flowDomsd(blk, level, sps)%x(i1,     j1,     k1,     1:3))

        if (doVisc) then
            volC = flowDoms(blk, level, sps)%vol(i1, j1, k1)
            if (volC > 1.0e-30_realType) then
                inv2Vol = half / volC
                inv2Vold = -inv2Vol * flowDomsd(blk, level, sps)%vol(i1, j1, k1) / volC
            else
                inv2Vol = half / 1.0e-30_realType
                inv2Vold = zero
            end if

            sip = flowDoms(blk, level, sps)%si(i1, j1, k1, 1:3)
            sim = flowDoms(blk, level, sps)%si(i1 - 1, j1, k1, 1:3)
            sjp = flowDoms(blk, level, sps)%sj(i1, j1, k1, 1:3)
            sjm = flowDoms(blk, level, sps)%sj(i1, j1 - 1, k1, 1:3)
            skp = flowDoms(blk, level, sps)%sk(i1, j1, k1, 1:3)
            skm = flowDoms(blk, level, sps)%sk(i1, j1, k1 - 1, 1:3)

            sipd = flowDomsd(blk, level, sps)%si(i1, j1, k1, 1:3)
            simd = flowDomsd(blk, level, sps)%si(i1 - 1, j1, k1, 1:3)
            sjpd = flowDomsd(blk, level, sps)%sj(i1, j1, k1, 1:3)
            sjmd = flowDomsd(blk, level, sps)%sj(i1, j1 - 1, k1, 1:3)
            skpd = flowDomsd(blk, level, sps)%sk(i1, j1, k1, 1:3)
            skmd = flowDomsd(blk, level, sps)%sk(i1, j1, k1 - 1, 1:3)

            call gradVel_d(ivx, buf(16:18), bufd(16:18))
            call gradVel_d(ivy, buf(19:21), bufd(19:21))
            call gradVel_d(ivz, buf(22:24), bufd(22:24))

            call cellAA_d(i1 + 1, j1, k1, aip, aipd)
            call cellAA_d(i1 - 1, j1, k1, aim, aimd)
            call cellAA_d(i1, j1 + 1, k1, ajp, ajpd)
            call cellAA_d(i1, j1 - 1, k1, ajm, ajmd)
            call cellAA_d(i1, j1, k1 + 1, akp, akpd)
            call cellAA_d(i1, j1, k1 - 1, akm, akmd)

            gSum = aip * sip - aim * sim + ajp * sjp - ajm * sjm + akp * skp - akm * skm
            gSumd = aipd * sip + aip * sipd - aimd * sim - aim * simd &
                  + ajpd * sjp + ajp * sjpd - ajmd * sjm - ajm * sjmd &
                  + akpd * skp + akp * skpd - akmd * skm - akm * skmd
            buf(25:27) = inv2Vol * gSum
            bufd(25:27) = inv2Vold * gSum + inv2Vol * gSumd
        else
            buf(16:27) = zero
            bufd(16:27) = zero
        end if

    contains

        subroutine gradVel_d(iv, gOut, gOutd)
            integer(kind=intType), intent(in) :: iv
            real(kind=realType), intent(out) :: gOut(3), gOutd(3)
            real(kind=realType) :: gs(3), gsd(3)
            gs = flowDoms(blk, level, sps)%w(i1 + 1, j1, k1, iv) * sip - flowDoms(blk, level, sps)%w(i1 - 1, j1, k1, iv) * sim + &
                 flowDoms(blk, level, sps)%w(i1, j1 + 1, k1, iv) * sjp - flowDoms(blk, level, sps)%w(i1, j1 - 1, k1, iv) * sjm + &
                 flowDoms(blk, level, sps)%w(i1, j1, k1 + 1, iv) * skp - flowDoms(blk, level, sps)%w(i1, j1, k1 - 1, iv) * skm
            gsd = flowDomsd(blk, level, sps)%w(i1 + 1, j1, k1, iv) * sip + flowDoms(blk, level, sps)%w(i1 + 1, j1, k1, iv) * sipd &
                - flowDomsd(blk, level, sps)%w(i1 - 1, j1, k1, iv) * sim - flowDoms(blk, level, sps)%w(i1 - 1, j1, k1, iv) * simd &
                + flowDomsd(blk, level, sps)%w(i1, j1 + 1, k1, iv) * sjp + flowDoms(blk, level, sps)%w(i1, j1 + 1, k1, iv) * sjpd &
                - flowDomsd(blk, level, sps)%w(i1, j1 - 1, k1, iv) * sjm - flowDoms(blk, level, sps)%w(i1, j1 - 1, k1, iv) * sjmd &
                + flowDomsd(blk, level, sps)%w(i1, j1, k1 + 1, iv) * skp + flowDoms(blk, level, sps)%w(i1, j1, k1 + 1, iv) * skpd &
                - flowDomsd(blk, level, sps)%w(i1, j1, k1 - 1, iv) * skm - flowDoms(blk, level, sps)%w(i1, j1, k1 - 1, iv) * skmd
            gOut = inv2Vol * gs
            gOutd = inv2Vold * gs + inv2Vol * gsd
        end subroutine gradVel_d

        subroutine cellAA_d(ii, jj, kk, aaVal, aaVald)
            integer(kind=intType), intent(in) :: ii, jj, kk
            real(kind=realType), intent(out) :: aaVal, aaVald
            real(kind=realType) :: rC, rCd, pC, pCd, gC, gCd
            rC = flowDoms(blk, level, sps)%w(ii, jj, kk, irho)
            pC = flowDoms(blk, level, sps)%p(ii, jj, kk)
            gC = flowDoms(blk, level, sps)%gamma(ii, jj, kk)
            pCd = flowDomsd(blk, level, sps)%p(ii, jj, kk)
            gCd = flowDomsd(blk, level, sps)%gamma(ii, jj, kk)
            if (rC > 1.0e-20_realType) then
                rCd = flowDomsd(blk, level, sps)%w(ii, jj, kk, irho)
            else
                rC = 1.0e-20_realType
                rCd = zero
            end if
            aaVal = gC * pC / rC
            aaVald = (gCd * pC + gC * pCd - aaVal * rCd) / rC
        end subroutine cellAA_d

    end subroutine packCellFluxState_d

    subroutine packCellFluxState_b(blk, level, sps, int1, int2, halo1, useSecondOrder, doVisc, useSpatial, bufb)
        use block, only: flowDoms, flowDomsd
        implicit none

        integer(kind=intType), intent(in) :: blk, level, sps
        integer(kind=intType), intent(in) :: int1(3), int2(3), halo1(3)
        logical, intent(in) :: useSecondOrder, doVisc, useSpatial
        real(kind=realType), intent(in) :: bufb(27)

        integer(kind=intType) :: i1, j1, k1, i2, j2, k2, ih, jh, kh, c
        real(kind=realType) :: w1(5), w2(5), wh(5), wf(5), w1b(5), w2b(5), whb(5), wfb(5)
        real(kind=realType) :: d1, d2, num, den, ratio, phi, phib, d1b, d2b
        real(kind=realType) :: rhoS, gam1, aa1, volC, inv2Vol, inv2Volb
        real(kind=realType) :: sip(3), sim(3), sjp(3), sjm(3), skp(3), skm(3)
        real(kind=realType) :: sipb(3), simb(3), sjpb(3), sjmb(3), skpb(3), skmb(3)
        real(kind=realType) :: aip, aim, ajp, ajm, akp, akm, gSum(3), gSumb(3)
        logical :: clamped

        i1 = int1(1); j1 = int1(2); k1 = int1(3)
        i2 = int2(1); j2 = int2(2); k2 = int2(3)
        ih = halo1(1); jh = halo1(2); kh = halo1(3)

        ! 1. Reverse viscous gradients (buf(16:27))
        if (doVisc) then
            volC = flowDoms(blk, level, sps)%vol(i1, j1, k1)
            inv2Vol = half / max(volC, 1.0e-30_realType)
            sip = flowDoms(blk, level, sps)%si(i1, j1, k1, 1:3)
            sim = flowDoms(blk, level, sps)%si(i1 - 1, j1, k1, 1:3)
            sjp = flowDoms(blk, level, sps)%sj(i1, j1, k1, 1:3)
            sjm = flowDoms(blk, level, sps)%sj(i1, j1 - 1, k1, 1:3)
            skp = flowDoms(blk, level, sps)%sk(i1, j1, k1, 1:3)
            skm = flowDoms(blk, level, sps)%sk(i1, j1, k1 - 1, 1:3)

            inv2Volb = zero
            sipb = zero; simb = zero; sjpb = zero; sjmb = zero; skpb = zero; skmb = zero

            ! Reverse buf(25:27) = inv2Vol * grad(a^2)
            aip = cellAA_val(i1 + 1, j1, k1)
            aim = cellAA_val(i1 - 1, j1, k1)
            ajp = cellAA_val(i1, j1 + 1, k1)
            ajm = cellAA_val(i1, j1 - 1, k1)
            akp = cellAA_val(i1, j1, k1 + 1)
            akm = cellAA_val(i1, j1, k1 - 1)
            gSum = aip * sip - aim * sim + ajp * sjp - ajm * sjm + akp * skp - akm * skm
            inv2Volb = inv2Volb + dot_product(gSum, bufb(25:27))
            gSumb = inv2Vol * bufb(25:27)

            call cellAA_b(i1 + 1, j1, k1, dot_product(sip, gSumb))
            call cellAA_b(i1 - 1, j1, k1, -dot_product(sim, gSumb))
            call cellAA_b(i1, j1 + 1, k1, dot_product(sjp, gSumb))
            call cellAA_b(i1, j1 - 1, k1, -dot_product(sjm, gSumb))
            call cellAA_b(i1, j1, k1 + 1, dot_product(skp, gSumb))
            call cellAA_b(i1, j1, k1 - 1, -dot_product(skm, gSumb))
            if (useSpatial) then
                sipb = sipb + aip * gSumb
                simb = simb - aim * gSumb
                sjpb = sjpb + ajp * gSumb
                sjmb = sjmb - ajm * gSumb
                skpb = skpb + akp * gSumb
                skmb = skmb - akm * gSumb
            end if

            call gradVel_b(ivz, bufb(22:24))
            call gradVel_b(ivy, bufb(19:21))
            call gradVel_b(ivx, bufb(16:18))

            if (useSpatial) then
                flowDomsd(blk, level, sps)%si(i1, j1, k1, 1:3) = flowDomsd(blk, level, sps)%si(i1, j1, k1, 1:3) + sipb
                flowDomsd(blk, level, sps)%si(i1 - 1, j1, k1, 1:3) = flowDomsd(blk, level, sps)%si(i1 - 1, j1, k1, 1:3) + simb
                flowDomsd(blk, level, sps)%sj(i1, j1, k1, 1:3) = flowDomsd(blk, level, sps)%sj(i1, j1, k1, 1:3) + sjpb
                flowDomsd(blk, level, sps)%sj(i1, j1 - 1, k1, 1:3) = flowDomsd(blk, level, sps)%sj(i1, j1 - 1, k1, 1:3) + sjmb
                flowDomsd(blk, level, sps)%sk(i1, j1, k1, 1:3) = flowDomsd(blk, level, sps)%sk(i1, j1, k1, 1:3) + skpb
                flowDomsd(blk, level, sps)%sk(i1, j1, k1 - 1, 1:3) = flowDomsd(blk, level, sps)%sk(i1, j1, k1 - 1, 1:3) + skmb
                if (volC > 1.0e-30_realType) then
                    flowDomsd(blk, level, sps)%vol(i1, j1, k1) = &
                        flowDomsd(blk, level, sps)%vol(i1, j1, k1) - (inv2Vol / volC) * inv2Volb
                end if
            end if
        end if

        ! 2. Reverse cell-center coordinates (buf(13:15))
        if (useSpatial) then
            flowDomsd(blk, level, sps)%x(i1 - 1, j1 - 1, k1 - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(i1 - 1, j1 - 1, k1 - 1, 1:3) + eighth * bufb(13:15)
            flowDomsd(blk, level, sps)%x(i1,     j1 - 1, k1 - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(i1,     j1 - 1, k1 - 1, 1:3) + eighth * bufb(13:15)
            flowDomsd(blk, level, sps)%x(i1 - 1, j1,     k1 - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(i1 - 1, j1,     k1 - 1, 1:3) + eighth * bufb(13:15)
            flowDomsd(blk, level, sps)%x(i1,     j1,     k1 - 1, 1:3) = &
                flowDomsd(blk, level, sps)%x(i1,     j1,     k1 - 1, 1:3) + eighth * bufb(13:15)
            flowDomsd(blk, level, sps)%x(i1 - 1, j1 - 1, k1,     1:3) = &
                flowDomsd(blk, level, sps)%x(i1 - 1, j1 - 1, k1,     1:3) + eighth * bufb(13:15)
            flowDomsd(blk, level, sps)%x(i1,     j1 - 1, k1,     1:3) = &
                flowDomsd(blk, level, sps)%x(i1,     j1 - 1, k1,     1:3) + eighth * bufb(13:15)
            flowDomsd(blk, level, sps)%x(i1 - 1, j1,     k1,     1:3) = &
                flowDomsd(blk, level, sps)%x(i1 - 1, j1,     k1,     1:3) + eighth * bufb(13:15)
            flowDomsd(blk, level, sps)%x(i1,     j1,     k1,     1:3) = &
                flowDomsd(blk, level, sps)%x(i1,     j1,     k1,     1:3) + eighth * bufb(13:15)
        end if

        ! 3. Reverse buf(6:12)
        w1 = (/flowDoms(blk, level, sps)%w(i1, j1, k1, irho), &
               flowDoms(blk, level, sps)%w(i1, j1, k1, ivx), &
               flowDoms(blk, level, sps)%w(i1, j1, k1, ivy), &
               flowDoms(blk, level, sps)%w(i1, j1, k1, ivz), &
               flowDoms(blk, level, sps)%p(i1, j1, k1)/)
        gam1 = flowDoms(blk, level, sps)%gamma(i1, j1, k1)
        rhoS = max(w1(1), 1.0e-20_realType)
        aa1 = gam1 * w1(5) / rhoS

        w1b = zero
        flowDomsd(blk, level, sps)%gamma(i1, j1, k1) = &
            flowDomsd(blk, level, sps)%gamma(i1, j1, k1) + bufb(6) + (w1(5) / rhoS) * bufb(12)
        w1b(5) = w1b(5) + (gam1 / rhoS) * bufb(12)
        if (w1(1) > 1.0e-20_realType) w1b(1) = w1b(1) - (aa1 / rhoS) * bufb(12)

        w1b(2:4) = w1b(2:4) + bufb(9:11)
        flowDomsd(blk, level, sps)%rev(i1, j1, k1) = flowDomsd(blk, level, sps)%rev(i1, j1, k1) + bufb(8)
        flowDomsd(blk, level, sps)%rlv(i1, j1, k1) = flowDomsd(blk, level, sps)%rlv(i1, j1, k1) + bufb(7)

        ! 4. Reverse MUSCL reconstruction buf(1:5)
        wfb = bufb(1:5)
        w2b = zero; whb = zero
        if (useSecondOrder) then
            w2 = (/flowDoms(blk, level, sps)%w(i2, j2, k2, irho), &
                   flowDoms(blk, level, sps)%w(i2, j2, k2, ivx), &
                   flowDoms(blk, level, sps)%w(i2, j2, k2, ivy), &
                   flowDoms(blk, level, sps)%w(i2, j2, k2, ivz), &
                   flowDoms(blk, level, sps)%p(i2, j2, k2)/)
            wh = (/flowDoms(blk, level, sps)%w(ih, jh, kh, irho), &
                   flowDoms(blk, level, sps)%w(ih, jh, kh, ivx), &
                   flowDoms(blk, level, sps)%w(ih, jh, kh, ivy), &
                   flowDoms(blk, level, sps)%w(ih, jh, kh, ivz), &
                   flowDoms(blk, level, sps)%p(ih, jh, kh)/)
            do c = 1, 5
                d1 = w1(c) - w2(c); d2 = wh(c) - w1(c)
                phi = max(zero, (two * d1 * d2 + 1.0e-20_realType) / (d1 * d1 + d2 * d2 + 1.0e-20_realType))
                wf(c) = w1(c) + fourth * phi * (d1 + d2)
            end do
            clamped = (wf(1) <= 0.1_realType * w1(1) .or. wf(5) <= 0.1_realType * w1(5))
            if (clamped) then
                w1b = w1b + wfb
            else
                do c = 1, 5
                    d1 = w1(c) - w2(c); d2 = wh(c) - w1(c)
                    num = two * d1 * d2 + 1.0e-20_realType
                    den = d1 * d1 + d2 * d2 + 1.0e-20_realType
                    ratio = num / den
                    w1b(c) = w1b(c) + wfb(c)
                    if (ratio > zero) then
                        phi = ratio
                        phib = fourth * (d1 + d2) * wfb(c)
                        d1b = fourth * phi * wfb(c) + (two * d2 - two * phi * d1) * phib / den
                        d2b = fourth * phi * wfb(c) + (two * d1 - two * phi * d2) * phib / den
                        w1b(c) = w1b(c) + d1b - d2b
                        w2b(c) = w2b(c) - d1b
                        whb(c) = whb(c) + d2b
                    end if
                end do
            end if
        else
            w1b = w1b + wfb
        end if

        flowDomsd(blk, level, sps)%w(i1, j1, k1, irho) = flowDomsd(blk, level, sps)%w(i1, j1, k1, irho) + w1b(1)
        flowDomsd(blk, level, sps)%w(i1, j1, k1, ivx)  = flowDomsd(blk, level, sps)%w(i1, j1, k1, ivx)  + w1b(2)
        flowDomsd(blk, level, sps)%w(i1, j1, k1, ivy)  = flowDomsd(blk, level, sps)%w(i1, j1, k1, ivy)  + w1b(3)
        flowDomsd(blk, level, sps)%w(i1, j1, k1, ivz)  = flowDomsd(blk, level, sps)%w(i1, j1, k1, ivz)  + w1b(4)
        flowDomsd(blk, level, sps)%p(i1, j1, k1)       = flowDomsd(blk, level, sps)%p(i1, j1, k1)       + w1b(5)

        if (useSecondOrder) then
            flowDomsd(blk, level, sps)%w(i2, j2, k2, irho) = flowDomsd(blk, level, sps)%w(i2, j2, k2, irho) + w2b(1)
            flowDomsd(blk, level, sps)%w(i2, j2, k2, ivx)  = flowDomsd(blk, level, sps)%w(i2, j2, k2, ivx)  + w2b(2)
            flowDomsd(blk, level, sps)%w(i2, j2, k2, ivy)  = flowDomsd(blk, level, sps)%w(i2, j2, k2, ivy)  + w2b(3)
            flowDomsd(blk, level, sps)%w(i2, j2, k2, ivz)  = flowDomsd(blk, level, sps)%w(i2, j2, k2, ivz)  + w2b(4)
            flowDomsd(blk, level, sps)%p(i2, j2, k2)       = flowDomsd(blk, level, sps)%p(i2, j2, k2)       + w2b(5)

            flowDomsd(blk, level, sps)%w(ih, jh, kh, irho) = flowDomsd(blk, level, sps)%w(ih, jh, kh, irho) + whb(1)
            flowDomsd(blk, level, sps)%w(ih, jh, kh, ivx)  = flowDomsd(blk, level, sps)%w(ih, jh, kh, ivx)  + whb(2)
            flowDomsd(blk, level, sps)%w(ih, jh, kh, ivy)  = flowDomsd(blk, level, sps)%w(ih, jh, kh, ivy)  + whb(3)
            flowDomsd(blk, level, sps)%w(ih, jh, kh, ivz)  = flowDomsd(blk, level, sps)%w(ih, jh, kh, ivz)  + whb(4)
            flowDomsd(blk, level, sps)%p(ih, jh, kh)       = flowDomsd(blk, level, sps)%p(ih, jh, kh)       + whb(5)
        end if

    contains

        real(kind=realType) function cellAA_val(ii, jj, kk) result(val)
            integer(kind=intType), intent(in) :: ii, jj, kk
            val = flowDoms(blk, level, sps)%gamma(ii, jj, kk) * flowDoms(blk, level, sps)%p(ii, jj, kk) / &
                  max(flowDoms(blk, level, sps)%w(ii, jj, kk, irho), 1.0e-20_realType)
        end function cellAA_val

        subroutine cellAA_b(ii, jj, kk, aab)
            integer(kind=intType), intent(in) :: ii, jj, kk
            real(kind=realType), intent(in) :: aab
            real(kind=realType) :: rC, rS, pC, gC, aaV
            rC = flowDoms(blk, level, sps)%w(ii, jj, kk, irho)
            rS = max(rC, 1.0e-20_realType)
            pC = flowDoms(blk, level, sps)%p(ii, jj, kk)
            gC = flowDoms(blk, level, sps)%gamma(ii, jj, kk)
            aaV = gC * pC / rS
            flowDomsd(blk, level, sps)%gamma(ii, jj, kk) = flowDomsd(blk, level, sps)%gamma(ii, jj, kk) + (pC / rS) * aab
            flowDomsd(blk, level, sps)%p(ii, jj, kk) = flowDomsd(blk, level, sps)%p(ii, jj, kk) + (gC / rS) * aab
            if (rC > 1.0e-20_realType) then
                flowDomsd(blk, level, sps)%w(ii, jj, kk, irho) = &
                    flowDomsd(blk, level, sps)%w(ii, jj, kk, irho) - (aaV / rS) * aab
            end if
        end subroutine cellAA_b

        subroutine gradVel_b(iv, gb)
            integer(kind=intType), intent(in) :: iv
            real(kind=realType), intent(in) :: gb(3)
            real(kind=realType) :: gs(3), gsb(3)
            gs = flowDoms(blk, level, sps)%w(i1 + 1, j1, k1, iv) * sip - flowDoms(blk, level, sps)%w(i1 - 1, j1, k1, iv) * sim + &
                 flowDoms(blk, level, sps)%w(i1, j1 + 1, k1, iv) * sjp - flowDoms(blk, level, sps)%w(i1, j1 - 1, k1, iv) * sjm + &
                 flowDoms(blk, level, sps)%w(i1, j1, k1 + 1, iv) * skp - flowDoms(blk, level, sps)%w(i1, j1, k1 - 1, iv) * skm
            inv2Volb = inv2Volb + dot_product(gs, gb)
            gsb = inv2Vol * gb
            flowDomsd(blk, level, sps)%w(i1 + 1, j1, k1, iv) = &
                flowDomsd(blk, level, sps)%w(i1 + 1, j1, k1, iv) + dot_product(sip, gsb)
            flowDomsd(blk, level, sps)%w(i1 - 1, j1, k1, iv) = &
                flowDomsd(blk, level, sps)%w(i1 - 1, j1, k1, iv) - dot_product(sim, gsb)
            flowDomsd(blk, level, sps)%w(i1, j1 + 1, k1, iv) = &
                flowDomsd(blk, level, sps)%w(i1, j1 + 1, k1, iv) + dot_product(sjp, gsb)
            flowDomsd(blk, level, sps)%w(i1, j1 - 1, k1, iv) = &
                flowDomsd(blk, level, sps)%w(i1, j1 - 1, k1, iv) - dot_product(sjm, gsb)
            flowDomsd(blk, level, sps)%w(i1, j1, k1 + 1, iv) = &
                flowDomsd(blk, level, sps)%w(i1, j1, k1 + 1, iv) + dot_product(skp, gsb)
            flowDomsd(blk, level, sps)%w(i1, j1, k1 - 1, iv) = &
                flowDomsd(blk, level, sps)%w(i1, j1, k1 - 1, iv) - dot_product(skm, gsb)
            if (useSpatial) then
                sipb = sipb + flowDoms(blk, level, sps)%w(i1 + 1, j1, k1, iv) * gsb
                simb = simb - flowDoms(blk, level, sps)%w(i1 - 1, j1, k1, iv) * gsb
                sjpb = sjpb + flowDoms(blk, level, sps)%w(i1, j1 + 1, k1, iv) * gsb
                sjmb = sjmb - flowDoms(blk, level, sps)%w(i1, j1 - 1, k1, iv) * gsb
                skpb = skpb + flowDoms(blk, level, sps)%w(i1, j1, k1 + 1, iv) * gsb
                skmb = skmb - flowDoms(blk, level, sps)%w(i1, j1, k1 - 1, iv) * gsb
            end if
        end subroutine gradVel_b

    end subroutine packCellFluxState_b

    ! =========================================================================
    ! ALE Central + Roe Upwind Facet Flux AD (Forward & Reverse)
    ! =========================================================================

    subroutine evalFacetRoeFlux_d(wL, wLd, gamL, gamLd, wR, wRd, gamR, gamRd, &
                                  sVec, sVecd, sFace, sFaced, rFilIn, flux, fluxd)
        implicit none
        real(kind=realType), intent(in) :: wL(5), wLd(5), gamL, gamLd, wR(5), wRd(5), gamR, gamRd
        real(kind=realType), intent(in) :: sVec(3), sVecd(3), sFace, sFaced, rFilIn
        real(kind=realType), intent(out) :: flux(5), fluxd(5)

        real(kind=realType) :: area, aread, invA, invAd, nx, nxd, ny, nyd, nz, nzd, rFace, rFaced
        real(kind=realType) :: gamF, gamFd, gm1, gm1d
        real(kind=realType) :: rhoL, rhoLd, uL, uLd, vL, vLd, wvL, wvLd, pL, pLd, EtL, EtLd
        real(kind=realType) :: rhoR, rhoRd, uR, uRd, vR, vRd, wvR, wvRd, pR, pRd, EtR, EtRd
        real(kind=realType) :: vnL, vnLd, vnR, vnRd, qL, qLd, qR, qRd, rqL, rqLd, rqR, rqRd, pAvg, pAvgd
        real(kind=realType) :: zL, zLd, zR, zRd, invZ, invZd, uAvg, uAvgd, vAvg, vAvgd, wAvg, wAvgd, hAvg, hAvgd
        real(kind=realType) :: alphaAvg, alphaAvgd, a2raw, a2rawd, a2Avg, a2Avgd, aAvg, aAvgd
        real(kind=realType) :: unAvg, unAvgd, ovaAvg, ovaAvgd, ova2Avg, ova2Avgd
        real(kind=realType) :: duN, duNd, cL, cLd, cR, cRd, eta, etad, dcAbsd, duAbsd
        real(kind=realType) :: l1u, l1ud, l2u, l2ud, l3u, l3ud
        real(kind=realType) :: l1r, l1rd, l2r, l2rd, l3r, l3rd
        real(kind=realType) :: l1ef, l1efd, l2ef, l2efd, l3ef, l3efd
        real(kind=realType) :: lam1, lam1d, lam2, lam2d, lam3, lam3d, tmp
        real(kind=realType) :: dr, drd, dru, drud, drv, drvd, drw, drwd, drE, drEd
        real(kind=realType) :: abv1, abv1d, abv2, abv2d, abv3, abv3d, abv4, abv4d, abv5, abv5d
        real(kind=realType) :: abv6, abv6d, abv7, abv7d, pf

        area = sqrt(sVec(1)**2 + sVec(2)**2 + sVec(3)**2)
        if (area <= 1.0e-30_realType) then
            flux = zero; fluxd = zero
            return
        end if
        aread = dot_product(sVec, sVecd) / area
        invA = one / area
        invAd = -invA * invA * aread
        nx = sVec(1) * invA; nxd = sVecd(1) * invA + sVec(1) * invAd
        ny = sVec(2) * invA; nyd = sVecd(2) * invA + sVec(2) * invAd
        nz = sVec(3) * invA; nzd = sVecd(3) * invA + sVec(3) * invAd
        rFace = sFace * invA; rFaced = sFaced * invA + sFace * invAd

        gamF = half * (gamL + gamR); gamFd = half * (gamLd + gamRd)
        if (gamF - one > 1.0e-6_realType) then
            gm1 = gamF - one; gm1d = gamFd
        else
            gm1 = 1.0e-6_realType; gm1d = zero
        end if

        if (wL(1) > 1.0e-15_realType) then; rhoL = wL(1); rhoLd = wLd(1); else; rhoL = 1.0e-15_realType; rhoLd = zero; end if
        uL = wL(2); uLd = wLd(2); vL = wL(3); vLd = wLd(3); wvL = wL(4); wvLd = wLd(4)
        if (wL(5) > 1.0e-15_realType) then; pL = wL(5); pLd = wLd(5); else; pL = 1.0e-15_realType; pLd = zero; end if

        if (wR(1) > 1.0e-15_realType) then; rhoR = wR(1); rhoRd = wRd(1); else; rhoR = 1.0e-15_realType; rhoRd = zero; end if
        uR = wR(2); uRd = wRd(2); vR = wR(3); vRd = wRd(3); wvR = wR(4); wvRd = wRd(4)
        if (wR(5) > 1.0e-15_realType) then; pR = wR(5); pRd = wRd(5); else; pR = 1.0e-15_realType; pRd = zero; end if

        EtL = pL / gm1 + half * rhoL * (uL * uL + vL * vL + wvL * wvL)
        EtLd = (pLd * gm1 - pL * gm1d) / (gm1 * gm1) &
             + half * rhoLd * (uL * uL + vL * vL + wvL * wvL) &
             + rhoL * (uL * uLd + vL * vLd + wvL * wvLd)
        EtR = pR / gm1 + half * rhoR * (uR * uR + vR * vR + wvR * wvR)
        EtRd = (pRd * gm1 - pR * gm1d) / (gm1 * gm1) &
             + half * rhoRd * (uR * uR + vR * vR + wvR * wvR) &
             + rhoR * (uR * uRd + vR * vRd + wvR * wvRd)

        vnL = uL * sVec(1) + vL * sVec(2) + wvL * sVec(3)
        vnLd = uLd * sVec(1) + uL * sVecd(1) + vLd * sVec(2) + vL * sVecd(2) + wvLd * sVec(3) + wvL * sVecd(3)
        vnR = uR * sVec(1) + vR * sVec(2) + wvR * sVec(3)
        vnRd = uRd * sVec(1) + uR * sVecd(1) + vRd * sVec(2) + vR * sVecd(2) + wvRd * sVec(3) + wvR * sVecd(3)
        qL = half * (vnL - sFace); qLd = half * (vnLd - sFaced)
        qR = half * (vnR - sFace); qRd = half * (vnRd - sFaced)
        rqL = rhoL * qL; rqLd = rhoLd * qL + rhoL * qLd
        rqR = rhoR * qR; rqRd = rhoRd * qR + rhoR * qRd
        pAvg = half * (pL + pR); pAvgd = half * (pLd + pRd)

        flux(1) = rqL + rqR
        fluxd(1) = rqLd + rqRd
        flux(2) = rqL * uL + rqR * uR + pAvg * sVec(1)
        fluxd(2) = rqLd * uL + rqL * uLd + rqRd * uR + rqR * uRd + pAvgd * sVec(1) + pAvg * sVecd(1)
        flux(3) = rqL * vL + rqR * vR + pAvg * sVec(2)
        fluxd(3) = rqLd * vL + rqL * vLd + rqRd * vR + rqR * vRd + pAvgd * sVec(2) + pAvg * sVecd(2)
        flux(4) = rqL * wvL + rqR * wvR + pAvg * sVec(3)
        fluxd(4) = rqLd * wvL + rqL * wvLd + rqRd * wvR + rqR * wvRd + pAvgd * sVec(3) + pAvg * sVecd(3)
        flux(5) = qL * EtL + qR * EtR + half * (vnL * pL + vnR * pR)
        fluxd(5) = qLd * EtL + qL * EtLd + qRd * EtR + qR * EtRd &
                 + half * (vnLd * pL + vnL * pLd + vnRd * pR + vnR * pRd)

        pf = half * rFilIn
        if (abs(pf) <= thresholdReal) return

        zL = sqrt(rhoL); zLd = half * rhoLd / zL
        zR = sqrt(rhoR); zRd = half * rhoRd / zR
        invZ = one / (zL + zR); invZd = -invZ * invZ * (zLd + zRd)

        dr = rhoR - rhoL; drd = rhoRd - rhoLd
        dru = rhoR * uR - rhoL * uL; drud = rhoRd * uR + rhoR * uRd - rhoLd * uL - rhoL * uLd
        drv = rhoR * vR - rhoL * vL; drvd = rhoRd * vR + rhoR * vRd - rhoLd * vL - rhoL * vLd
        drw = rhoR * wvR - rhoL * wvL; drwd = rhoRd * wvR + rhoR * wvRd - rhoLd * wvL - rhoL * wvLd
        drE = EtR - EtL; drEd = EtRd - EtLd

        uAvg = invZ * (zL * uL + zR * uR)
        uAvgd = invZd * (zL * uL + zR * uR) + invZ * (zLd * uL + zL * uLd + zRd * uR + zR * uRd)
        vAvg = invZ * (zL * vL + zR * vR)
        vAvgd = invZd * (zL * vL + zR * vR) + invZ * (zLd * vL + zL * vLd + zRd * vR + zR * vRd)
        wAvg = invZ * (zL * wvL + zR * wvR)
        wAvgd = invZd * (zL * wvL + zR * wvR) + invZ * (zLd * wvL + zL * wvLd + zRd * wvR + zR * wvRd)
        hAvg = invZ * ((EtL + pL) / zL + (EtR + pR) / zR)
        hAvgd = invZd * ((EtL + pL) / zL + (EtR + pR) / zR) + invZ * ( &
            ((EtLd + pLd) * zL - (EtL + pL) * zLd) / rhoL + &
            ((EtRd + pRd) * zR - (EtR + pR) * zRd) / rhoR)

        alphaAvg = half * (uAvg * uAvg + vAvg * vAvg + wAvg * wAvg)
        alphaAvgd = uAvg * uAvgd + vAvg * vAvgd + wAvg * wAvgd
        a2raw = gm1 * (hAvg - alphaAvg)
        a2rawd = gm1d * (hAvg - alphaAvg) + gm1 * (hAvgd - alphaAvgd)
        if (abs(a2raw) > 1.0e-20_realType) then
            a2Avg = abs(a2raw)
            a2Avgd = sign(one, a2raw) * a2rawd
        else
            a2Avg = 1.0e-20_realType
            a2Avgd = zero
        end if
        aAvg = sqrt(a2Avg); aAvgd = half * a2Avgd / aAvg
        unAvg = uAvg * nx + vAvg * ny + wAvg * nz
        unAvgd = uAvgd * nx + uAvg * nxd + vAvgd * ny + vAvg * nyd + wAvgd * nz + wAvg * nzd
        ovaAvg = one / aAvg; ovaAvgd = -ovaAvg * ovaAvg * aAvgd
        ova2Avg = one / a2Avg; ova2Avgd = -ova2Avg * ova2Avg * a2Avgd

        duN = (uL - uR) * nx + (vL - vR) * ny + (wvL - wvR) * nz
        duNd = (uLd - uRd) * nx + (uL - uR) * nxd + (vLd - vRd) * ny + (vL - vR) * nyd &
             + (wvLd - wvRd) * nz + (wvL - wvR) * nzd
        cL = sqrt(gamF * pL / rhoL)
        cLd = half * ((gamFd * pL + gamF * pLd) * rhoL - gamF * pL * rhoLd) / (rhoL * rhoL * cL)
        cR = sqrt(gamF * pR / rhoR)
        cRd = half * ((gamFd * pR + gamF * pRd) * rhoR - gamF * pR * rhoRd) / (rhoR * rhoR * cR)
        if (duN > zero) then; duAbsd = duNd; else if (duN < zero) then; duAbsd = -duNd; else; duAbsd = zero; end if
        if (cL - cR > zero) then
            dcAbsd = cLd - cRd
        else if (cL - cR < zero) then
            dcAbsd = -(cLd - cRd)
        else
            dcAbsd = zero
        end if
        eta = half * (abs(duN) + abs(cL - cR))
        etad = half * (duAbsd + dcAbsd)

        l1u = unAvg - rFace + aAvg; l1ud = unAvgd - rFaced + aAvgd
        l2u = unAvg - rFace - aAvg; l2ud = unAvgd - rFaced - aAvgd
        l3u = unAvg - rFace;        l3ud = unAvgd - rFaced
        l1r = abs(l1u); if (l1u > zero) then; l1rd = l1ud; else if (l1u < zero) then; l1rd = -l1ud; else; l1rd = zero; end if
        l2r = abs(l2u); if (l2u > zero) then; l2rd = l2ud; else if (l2u < zero) then; l2rd = -l2ud; else; l2rd = zero; end if
        l3r = abs(l3u); if (l3u > zero) then; l3rd = l3ud; else if (l3u < zero) then; l3rd = -l3ud; else; l3rd = zero; end if

        l1ef = l1r; l1efd = l1rd
        l2ef = l2r; l2efd = l2rd
        l3ef = l3r; l3efd = l3rd
        tmp = two * eta
        if (eta > 1.0e-20_realType) then
            if (l1r < tmp) then
                l1ef = eta + fourth * l1r * l1r / eta
                l1efd = (one - fourth * (l1r / eta)**2) * etad + half * (l1r / eta) * l1rd
            end if
            if (l2r < tmp) then
                l2ef = eta + fourth * l2r * l2r / eta
                l2efd = (one - fourth * (l2r / eta)**2) * etad + half * (l2r / eta) * l2rd
            end if
            if (l3r < tmp) then
                l3ef = eta + fourth * l3r * l3r / eta
                l3efd = (one - fourth * (l3r / eta)**2) * etad + half * (l3r / eta) * l3rd
            end if
        end if

        lam1 = l1ef * area; lam1d = l1efd * area + l1ef * aread
        lam2 = l2ef * area; lam2d = l2efd * area + l2ef * aread
        lam3 = l3ef * area; lam3d = l3efd * area + l3ef * aread

        abv1 = half * (lam1 + lam2); abv1d = half * (lam1d + lam2d)
        abv2 = half * (lam1 - lam2); abv2d = half * (lam1d - lam2d)
        abv3 = abv1 - lam3; abv3d = abv1d - lam3d
        abv4 = gm1 * (alphaAvg * dr - uAvg * dru - vAvg * drv - wAvg * drw + drE)
        abv4d = gm1d * (alphaAvg * dr - uAvg * dru - vAvg * drv - wAvg * drw + drE) + gm1 * ( &
            alphaAvgd * dr + alphaAvg * drd - uAvgd * dru - uAvg * drud &
            - vAvgd * drv - vAvg * drvd - wAvgd * drw - wAvg * drwd + drEd)
        abv5 = nx * dru + ny * drv + nz * drw - unAvg * dr
        abv5d = nxd * dru + nx * drud + nyd * drv + ny * drvd + nzd * drw + nz * drwd - unAvgd * dr - unAvg * drd
        abv6 = abv3 * abv4 * ova2Avg + abv2 * abv5 * ovaAvg
        abv6d = abv3d * abv4 * ova2Avg + abv3 * abv4d * ova2Avg + abv3 * abv4 * ova2Avgd &
              + abv2d * abv5 * ovaAvg + abv2 * abv5d * ovaAvg + abv2 * abv5 * ovaAvgd
        abv7 = abv2 * abv4 * ovaAvg + abv3 * abv5
        abv7d = abv2d * abv4 * ovaAvg + abv2 * abv4d * ovaAvg + abv2 * abv4 * ovaAvgd &
              + abv3d * abv5 + abv3 * abv5d

        flux(1) = flux(1) - pf * (lam3 * dr + abv6)
        fluxd(1) = fluxd(1) - pf * (lam3d * dr + lam3 * drd + abv6d)
        flux(2) = flux(2) - pf * (lam3 * dru + uAvg * abv6 + nx * abv7)
        fluxd(2) = fluxd(2) - pf * (lam3d * dru + lam3 * drud + uAvgd * abv6 + uAvg * abv6d + nxd * abv7 + nx * abv7d)
        flux(3) = flux(3) - pf * (lam3 * drv + vAvg * abv6 + ny * abv7)
        fluxd(3) = fluxd(3) - pf * (lam3d * drv + lam3 * drvd + vAvgd * abv6 + vAvg * abv6d + nyd * abv7 + ny * abv7d)
        flux(4) = flux(4) - pf * (lam3 * drw + wAvg * abv6 + nz * abv7)
        fluxd(4) = fluxd(4) - pf * (lam3d * drw + lam3 * drwd + wAvgd * abv6 + wAvg * abv6d + nzd * abv7 + nz * abv7d)
        flux(5) = flux(5) - pf * (lam3 * drE + hAvg * abv6 + unAvg * abv7)
        fluxd(5) = fluxd(5) - pf * (lam3d * drE + lam3 * drEd + hAvgd * abv6 + hAvg * abv6d + unAvgd * abv7 + unAvg * abv7d)
    end subroutine evalFacetRoeFlux_d

    subroutine evalFacetRoeFlux_b(wL, wLb, gamL, gamLb, wR, wRb, gamR, gamRb, &
                                  sVec, sVecb, sFace, sFaceb, rFilIn, fluxb)
        implicit none
        real(kind=realType), intent(in) :: wL(5), gamL, wR(5), gamR, sVec(3), sFace, rFilIn, fluxb(5)
        real(kind=realType), intent(inout) :: wLb(5), gamLb, wRb(5), gamRb, sVecb(3), sFaceb

        real(kind=realType) :: area, invA, nx, ny, nz, rFace, gamF, gm1
        real(kind=realType) :: rhoL, uL, vL, wvL, pL, EtL, rhoR, uR, vR, wvR, pR, EtR
        real(kind=realType) :: vnL, vnR, qL, qR, rqL, rqR, pAvg
        real(kind=realType) :: zL, zR, invZ, uAvg, vAvg, wAvg, hAvg, alphaAvg, a2raw, a2Avg, aAvg
        real(kind=realType) :: unAvg, ovaAvg, ova2Avg, duN, cL, cR, eta, tmp, pf
        real(kind=realType) :: l1u, l2u, l3u, l1r, l2r, l3r, l1ef, l2ef, l3ef, lam1, lam2, lam3
        real(kind=realType) :: dr, dru, drv, drw, drE, abv1, abv2, abv3, abv4, abv5, abv6, abv7
        ! Adjoints
        real(kind=realType) :: areab, invAb, nxb, nyb, nzb, rFaceb, gamFb, gm1b
        real(kind=realType) :: rhoLb, uLb, vLb, wvLb, pLb, EtLb, rhoRb, uRb, vRb, wvRb, pRb, EtRb
        real(kind=realType) :: vnLb, vnRb, qLb, qRb, rqLb, rqRb, pAvgb
        real(kind=realType) :: zLb, zRb, invZb, uAvgb, vAvgb, wAvgb, hAvgb, alphaAvgb, a2rawb, a2Avgb, aAvgb
        real(kind=realType) :: unAvgb, ovaAvgb, ova2Avgb, duNb, cLb, cRb, etab
        real(kind=realType) :: l1ub, l2ub, l3ub, l1rb, l2rb, l3rb, l1efb, l2efb, l3efb, lam1b, lam2b, lam3b
        real(kind=realType) :: drb, drub, drvb, drwb, drEb, abv1b, abv2b, abv3b, abv4b, abv5b, abv6b, abv7b
        real(kind=realType) :: inner4, tmpH

        ! Forward recompute
        area = sqrt(sVec(1)**2 + sVec(2)**2 + sVec(3)**2)
        if (area <= 1.0e-30_realType) return
        invA = one / area
        nx = sVec(1) * invA; ny = sVec(2) * invA; nz = sVec(3) * invA
        rFace = sFace * invA

        gamF = half * (gamL + gamR)
        gm1 = max(gamF - one, 1.0e-6_realType)

        rhoL = max(wL(1), 1.0e-15_realType); uL = wL(2); vL = wL(3); wvL = wL(4); pL = max(wL(5), 1.0e-15_realType)
        rhoR = max(wR(1), 1.0e-15_realType); uR = wR(2); vR = wR(3); wvR = wR(4); pR = max(wR(5), 1.0e-15_realType)
        EtL = pL / gm1 + half * rhoL * (uL * uL + vL * vL + wvL * wvL)
        EtR = pR / gm1 + half * rhoR * (uR * uR + vR * vR + wvR * wvR)

        vnL = uL * sVec(1) + vL * sVec(2) + wvL * sVec(3)
        vnR = uR * sVec(1) + vR * sVec(2) + wvR * sVec(3)
        qL = half * (vnL - sFace); qR = half * (vnR - sFace)
        rqL = rhoL * qL; rqR = rhoR * qR; pAvg = half * (pL + pR)

        areab = zero; invAb = zero; nxb = zero; nyb = zero; nzb = zero; rFaceb = zero
        gamFb = zero; gm1b = zero
        rhoLb = zero; uLb = zero; vLb = zero; wvLb = zero; pLb = zero; EtLb = zero
        rhoRb = zero; uRb = zero; vRb = zero; wvRb = zero; pRb = zero; EtRb = zero

        ! Reverse Roe dissipation
        pf = half * rFilIn
        if (abs(pf) > thresholdReal) then
            zL = sqrt(rhoL); zR = sqrt(rhoR); invZ = one / (zL + zR)
            dr = rhoR - rhoL
            dru = rhoR * uR - rhoL * uL
            drv = rhoR * vR - rhoL * vL
            drw = rhoR * wvR - rhoL * wvL
            drE = EtR - EtL

            uAvg = invZ * (zL * uL + zR * uR)
            vAvg = invZ * (zL * vL + zR * vR)
            wAvg = invZ * (zL * wvL + zR * wvR)
            tmpH = (EtL + pL) / zL + (EtR + pR) / zR
            hAvg = invZ * tmpH

            alphaAvg = half * (uAvg * uAvg + vAvg * vAvg + wAvg * wAvg)
            a2raw = gm1 * (hAvg - alphaAvg)
            a2Avg = max(abs(a2raw), 1.0e-20_realType)
            aAvg = sqrt(a2Avg)
            unAvg = uAvg * nx + vAvg * ny + wAvg * nz
            ovaAvg = one / aAvg; ova2Avg = one / a2Avg

            duN = (uL - uR) * nx + (vL - vR) * ny + (wvL - wvR) * nz
            cL = sqrt(gamF * pL / rhoL); cR = sqrt(gamF * pR / rhoR)
            eta = half * (abs(duN) + abs(cL - cR))

            l1u = unAvg - rFace + aAvg; l1r = abs(l1u)
            l2u = unAvg - rFace - aAvg; l2r = abs(l2u)
            l3u = unAvg - rFace;        l3r = abs(l3u)
            l1ef = l1r; l2ef = l2r; l3ef = l3r
            tmp = two * eta
            if (eta > 1.0e-20_realType) then
                if (l1r < tmp) l1ef = eta + fourth * l1r * l1r / eta
                if (l2r < tmp) l2ef = eta + fourth * l2r * l2r / eta
                if (l3r < tmp) l3ef = eta + fourth * l3r * l3r / eta
            end if
            lam1 = l1ef * area; lam2 = l2ef * area; lam3 = l3ef * area

            abv1 = half * (lam1 + lam2)
            abv2 = half * (lam1 - lam2)
            abv3 = abv1 - lam3
            inner4 = alphaAvg * dr - uAvg * dru - vAvg * drv - wAvg * drw + drE
            abv4 = gm1 * inner4
            abv5 = nx * dru + ny * drv + nz * drw - unAvg * dr
            abv6 = abv3 * abv4 * ova2Avg + abv2 * abv5 * ovaAvg
            abv7 = abv2 * abv4 * ovaAvg + abv3 * abv5

            ! Reverse flux = flux_c - pf * (...)
            lam3b = -pf * (dr * fluxb(1) + dru * fluxb(2) + drv * fluxb(3) + drw * fluxb(4) + drE * fluxb(5))
            drb  = -pf * lam3 * fluxb(1)
            drub = -pf * lam3 * fluxb(2)
            drvb = -pf * lam3 * fluxb(3)
            drwb = -pf * lam3 * fluxb(4)
            drEb = -pf * lam3 * fluxb(5)
            abv6b = -pf * (fluxb(1) + uAvg * fluxb(2) + vAvg * fluxb(3) + wAvg * fluxb(4) + hAvg * fluxb(5))
            abv7b = -pf * (nx * fluxb(2) + ny * fluxb(3) + nz * fluxb(4) + unAvg * fluxb(5))
            uAvgb = -pf * abv6 * fluxb(2)
            vAvgb = -pf * abv6 * fluxb(3)
            wAvgb = -pf * abv6 * fluxb(4)
            hAvgb = -pf * abv6 * fluxb(5)
            nxb = nxb - pf * abv7 * fluxb(2)
            nyb = nyb - pf * abv7 * fluxb(3)
            nzb = nzb - pf * abv7 * fluxb(4)
            unAvgb = -pf * abv7 * fluxb(5)

            ! Reverse abv7, abv6
            abv2b = abv4 * ovaAvg * abv7b + abv5 * ovaAvg * abv6b
            abv3b = abv5 * abv7b + abv4 * ova2Avg * abv6b
            abv4b = abv2 * ovaAvg * abv7b + abv3 * ova2Avg * abv6b
            abv5b = abv3 * abv7b + abv2 * ovaAvg * abv6b
            ovaAvgb = abv2 * abv4 * abv7b + abv2 * abv5 * abv6b
            ova2Avgb = abv3 * abv4 * abv6b

            ! Reverse abv5, abv4
            nxb = nxb + dru * abv5b
            nyb = nyb + drv * abv5b
            nzb = nzb + drw * abv5b
            drub = drub + nx * abv5b
            drvb = drvb + ny * abv5b
            drwb = drwb + nz * abv5b
            unAvgb = unAvgb - dr * abv5b
            drb = drb - unAvg * abv5b

            gm1b = gm1b + inner4 * abv4b
            alphaAvgb = gm1 * dr * abv4b
            drb = drb + gm1 * alphaAvg * abv4b
            uAvgb = uAvgb - gm1 * dru * abv4b
            drub = drub - gm1 * uAvg * abv4b
            vAvgb = vAvgb - gm1 * drv * abv4b
            drvb = drvb - gm1 * vAvg * abv4b
            wAvgb = wAvgb - gm1 * drw * abv4b
            drwb = drwb - gm1 * wAvg * abv4b
            drEb = drEb + gm1 * abv4b

            ! Reverse abv3, abv2, abv1, lam1..3
            abv1b = abv3b
            lam3b = lam3b - abv3b
            lam1b = half * (abv1b + abv2b)
            lam2b = half * (abv1b - abv2b)

            l1efb = area * lam1b; areab = areab + l1ef * lam1b
            l2efb = area * lam2b; areab = areab + l2ef * lam2b
            l3efb = area * lam3b; areab = areab + l3ef * lam3b

            etab = zero
            l1rb = l1efb; l2rb = l2efb; l3rb = l3efb
            if (eta > 1.0e-20_realType) then
                if (l1r < tmp) then
                    etab = etab + (one - fourth * (l1r / eta)**2) * l1efb
                    l1rb = half * (l1r / eta) * l1efb
                end if
                if (l2r < tmp) then
                    etab = etab + (one - fourth * (l2r / eta)**2) * l2efb
                    l2rb = half * (l2r / eta) * l2efb
                end if
                if (l3r < tmp) then
                    etab = etab + (one - fourth * (l3r / eta)**2) * l3efb
                    l3rb = half * (l3r / eta) * l3efb
                end if
            end if

            if (l1u > zero) then; l1ub = l1rb; else if (l1u < zero) then; l1ub = -l1rb; else; l1ub = zero; end if
            if (l2u > zero) then; l2ub = l2rb; else if (l2u < zero) then; l2ub = -l2rb; else; l2ub = zero; end if
            if (l3u > zero) then; l3ub = l3rb; else if (l3u < zero) then; l3ub = -l3rb; else; l3ub = zero; end if

            unAvgb = unAvgb + l1ub + l2ub + l3ub
            rFaceb = rFaceb - (l1ub + l2ub + l3ub)
            aAvgb = l1ub - l2ub

            ! Reverse eta = 0.5*(|duN| + |cL - cR|)
            if (duN > zero) then; duNb = half * etab; else if (duN < zero) then; duNb = -half * etab; else; duNb = zero; end if
            if (cL - cR > zero) then
                cLb = half * etab; cRb = -half * etab
            else if (cL - cR < zero) then
                cLb = -half * etab; cRb = half * etab
            else
                cLb = zero; cRb = zero
            end if
            uLb = uLb + nx * duNb; uRb = uRb - nx * duNb
            vLb = vLb + ny * duNb; vRb = vRb - ny * duNb
            wvLb = wvLb + nz * duNb; wvRb = wvRb - nz * duNb
            nxb = nxb + (uL - uR) * duNb
            nyb = nyb + (vL - vR) * duNb
            nzb = nzb + (wvL - wvR) * duNb

            gamFb = gamFb + half * (pL / (rhoL * cL)) * cLb + half * (pR / (rhoR * cR)) * cRb
            pLb = pLb + half * (gamF / (rhoL * cL)) * cLb
            rhoLb = rhoLb - half * (gamF * pL / (rhoL * rhoL * cL)) * cLb
            pRb = pRb + half * (gamF / (rhoR * cR)) * cRb
            rhoRb = rhoRb - half * (gamF * pR / (rhoR * rhoR * cR)) * cRb

            ! Reverse ova2Avg, ovaAvg, unAvg, aAvg, a2Avg, alphaAvg
            a2Avgb = -ova2Avg * ova2Avg * ova2Avgb
            aAvgb = aAvgb - ovaAvg * ovaAvg * ovaAvgb
            uAvgb = uAvgb + nx * unAvgb; nxb = nxb + uAvg * unAvgb
            vAvgb = vAvgb + ny * unAvgb; nyb = nyb + vAvg * unAvgb
            wAvgb = wAvgb + nz * unAvgb; nzb = nzb + wAvg * unAvgb
            a2Avgb = a2Avgb + half * aAvgb / aAvg
            if (abs(a2raw) > 1.0e-20_realType) then
                a2rawb = sign(one, a2raw) * a2Avgb
            else
                a2rawb = zero
            end if
            gm1b = gm1b + (hAvg - alphaAvg) * a2rawb
            hAvgb = hAvgb + gm1 * a2rawb
            alphaAvgb = alphaAvgb - gm1 * a2rawb

            uAvgb = uAvgb + uAvg * alphaAvgb
            vAvgb = vAvgb + vAvg * alphaAvgb
            wAvgb = wAvgb + wAvg * alphaAvgb

            ! Reverse Roe averages uAvg, vAvg, wAvg, hAvg
            invZb = (zL * uL + zR * uR) * uAvgb + (zL * vL + zR * vR) * vAvgb &
                  + (zL * wvL + zR * wvR) * wAvgb + tmpH * hAvgb
            zLb = invZ * (uL * uAvgb + vL * vAvgb + wvL * wAvgb - ((EtL + pL) / rhoL) * hAvgb)
            zRb = invZ * (uR * uAvgb + vR * vAvgb + wvR * wAvgb - ((EtR + pR) / rhoR) * hAvgb)
            uLb = uLb + invZ * zL * uAvgb; uRb = uRb + invZ * zR * uAvgb
            vLb = vLb + invZ * zL * vAvgb; vRb = vRb + invZ * zR * vAvgb
            wvLb = wvLb + invZ * zL * wAvgb; wvRb = wvRb + invZ * zR * wAvgb
            EtLb = EtLb + (invZ / zL) * hAvgb; pLb = pLb + (invZ / zL) * hAvgb
            EtRb = EtRb + (invZ / zR) * hAvgb; pRb = pRb + (invZ / zR) * hAvgb

            ! Reverse dr..drE and zL, zR, invZ
            EtRb = EtRb + drEb; EtLb = EtLb - drEb
            rhoRb = rhoRb + drb + uR * drub + vR * drvb + wvR * drwb
            rhoLb = rhoLb - drb - uL * drub - vL * drvb - wvL * drwb
            uRb = uRb + rhoR * drub; uLb = uLb - rhoL * drub
            vRb = vRb + rhoR * drvb; vLb = vLb - rhoL * drvb
            wvRb = wvRb + rhoR * drwb; wvLb = wvLb - rhoL * drwb

            zLb = zLb - invZ * invZ * invZb
            zRb = zRb - invZ * invZ * invZb
            rhoLb = rhoLb + half * zLb / zL
            rhoRb = rhoRb + half * zRb / zR
        end if

        ! Reverse central ALE Euler flux
        rqLb = fluxb(1) + uL * fluxb(2) + vL * fluxb(3) + wvL * fluxb(4)
        rqRb = fluxb(1) + uR * fluxb(2) + vR * fluxb(3) + wvR * fluxb(4)
        uLb = uLb + rqL * fluxb(2); uRb = uRb + rqR * fluxb(2)
        vLb = vLb + rqL * fluxb(3); vRb = vRb + rqR * fluxb(3)
        wvLb = wvLb + rqL * fluxb(4); wvRb = wvRb + rqR * fluxb(4)
        pAvgb = sVec(1) * fluxb(2) + sVec(2) * fluxb(3) + sVec(3) * fluxb(4)
        sVecb(1) = sVecb(1) + pAvg * fluxb(2)
        sVecb(2) = sVecb(2) + pAvg * fluxb(3)
        sVecb(3) = sVecb(3) + pAvg * fluxb(4)

        qLb = rhoL * rqLb + EtL * fluxb(5)
        qRb = rhoR * rqRb + EtR * fluxb(5)
        rhoLb = rhoLb + qL * rqLb
        rhoRb = rhoRb + qR * rqRb
        EtLb = EtLb + qL * fluxb(5)
        EtRb = EtRb + qR * fluxb(5)
        vnLb = half * qLb + half * pL * fluxb(5)
        vnRb = half * qRb + half * pR * fluxb(5)
        sFaceb = sFaceb - half * (qLb + qRb)
        pLb = pLb + half * pAvgb + half * vnL * fluxb(5)
        pRb = pRb + half * pAvgb + half * vnR * fluxb(5)

        uLb = uLb + sVec(1) * vnLb; vLb = vLb + sVec(2) * vnLb; wvLb = wvLb + sVec(3) * vnLb
        uRb = uRb + sVec(1) * vnRb; vRb = vRb + sVec(2) * vnRb; wvRb = wvRb + sVec(3) * vnRb
        sVecb(1) = sVecb(1) + uL * vnLb + uR * vnRb
        sVecb(2) = sVecb(2) + vL * vnLb + vR * vnRb
        sVecb(3) = sVecb(3) + wvL * vnLb + wvR * vnRb

        ! Reverse EtL, EtR
        pLb = pLb + EtLb / gm1
        gm1b = gm1b - (pL / (gm1 * gm1)) * EtLb
        rhoLb = rhoLb + half * (uL * uL + vL * vL + wvL * wvL) * EtLb
        uLb = uLb + rhoL * uL * EtLb
        vLb = vLb + rhoL * vL * EtLb
        wvLb = wvLb + rhoL * wvL * EtLb

        pRb = pRb + EtRb / gm1
        gm1b = gm1b - (pR / (gm1 * gm1)) * EtRb
        rhoRb = rhoRb + half * (uR * uR + vR * vR + wvR * wvR) * EtRb
        uRb = uRb + rhoR * uR * EtRb
        vRb = vRb + rhoR * vR * EtRb
        wvRb = wvRb + rhoR * wvR * EtRb

        if (wL(1) > 1.0e-15_realType) wLb(1) = wLb(1) + rhoLb
        wLb(2) = wLb(2) + uLb; wLb(3) = wLb(3) + vLb; wLb(4) = wLb(4) + wvLb
        if (wL(5) > 1.0e-15_realType) wLb(5) = wLb(5) + pLb

        if (wR(1) > 1.0e-15_realType) wRb(1) = wRb(1) + rhoRb
        wRb(2) = wRb(2) + uRb; wRb(3) = wRb(3) + vRb; wRb(4) = wRb(4) + wvRb
        if (wR(5) > 1.0e-15_realType) wRb(5) = wRb(5) + pRb

        if (gamF - one > 1.0e-6_realType) gamFb = gamFb + gm1b
        gamLb = gamLb + half * gamFb
        gamRb = gamRb + half * gamFb

        ! Reverse rFace, nx, ny, nz, invA, area
        sFaceb = sFaceb + invA * rFaceb
        invAb = invAb + sFace * rFaceb + sVec(1) * nxb + sVec(2) * nyb + sVec(3) * nzb
        sVecb(1) = sVecb(1) + invA * nxb
        sVecb(2) = sVecb(2) + invA * nyb
        sVecb(3) = sVecb(3) + invA * nzb
        areab = areab - invA * invA * invAb
        sVecb = sVecb + (areab * invA) * sVec
    end subroutine evalFacetRoeFlux_b

    ! =========================================================================
    ! Symmetric Facet Viscous Flux AD (Forward & Reverse)
    ! =========================================================================

    subroutine evalFacetViscousFlux_d(vcL, vcLd, aaL, aaLd, rlvL, rlvLd, revL, revLd, gamL, gamLd, &
                                      xcL, xcLd, gL, gLd, gaL, gaLd, &
                                      vcR, vcRd, aaR, aaRd, rlvR, rlvRd, revR, revRd, gamR, gamRd, &
                                      xcR, xcRd, gR, gRd, gaR, gaRd, &
                                      sVec, sVecd, rFilIn, eddyModelIn, prLam, prTurb, &
                                      viscApprox, fVisc, fViscd)
        implicit none
        real(kind=realType), intent(in) :: vcL(3), vcLd(3), aaL, aaLd, rlvL, rlvLd, revL, revLd, gamL, gamLd
        real(kind=realType), intent(in) :: xcL(3), xcLd(3), gL(3, 3), gLd(3, 3), gaL(3), gaLd(3)
        real(kind=realType), intent(in) :: vcR(3), vcRd(3), aaR, aaRd, rlvR, rlvRd, revR, revRd, gamR, gamRd
        real(kind=realType), intent(in) :: xcR(3), xcRd(3), gR(3, 3), gRd(3, 3), gaR(3), gaRd(3)
        real(kind=realType), intent(in) :: sVec(3), sVecd(3), rFilIn, prLam, prTurb
        logical, intent(in) :: eddyModelIn, viscApprox
        real(kind=realType), intent(out) :: fVisc(4), fViscd(4)

        real(kind=realType) :: mul, muld, mue, mued, mut, mutd, gamAvg, gm1, gm1d, heatCoef, heatCoefd
        real(kind=realType) :: G(3, 3), Gd(3, 3), qg(3), qgd(3), dx(3), dxd(3), ds2, invDs, invDsd, es(3), esd(3)
        real(kind=realType) :: corr, corrd, fracDiv, fracDivd
        real(kind=realType) :: tauxx, tauxxd, tauyy, tauyyd, tauzz, tauzzd
        real(kind=realType) :: tauxy, tauxyd, tauxz, tauxzd, tauyz, tauyzd
        real(kind=realType) :: ubar, ubard, vbar, vbard, wbar, wbard, qx, qxd, qy, qyd, qz, qzd
        real(kind=realType) :: e1, e1d, e2, e2d, e3, e3d
        integer(kind=intType) :: c

        mul = half * rFilIn * (rlvL + rlvR)
        muld = half * rFilIn * (rlvLd + rlvRd)
        if (eddyModelIn) then
            mue = half * rFilIn * (revL + revR)
            mued = half * rFilIn * (revLd + revRd)
        else
            mue = zero; mued = zero
        end if
        mut = mul + mue; mutd = muld + mued

        gamAvg = half * (gamL + gamR)
        if (gamAvg - one > 1.0e-6_realType) then
            gm1 = gamAvg - one
            gm1d = half * (gamLd + gamRd)
        else
            gm1 = 1.0e-6_realType
            gm1d = zero
        end if
        heatCoef = mul / (prLam * gm1) + mue / (prTurb * gm1)
        heatCoefd = (muld / prLam + mued / prTurb) / gm1 - heatCoef * gm1d / gm1

        dx = xcR - xcL; dxd = xcRd - xcLd
        ds2 = dx(1)**2 + dx(2)**2 + dx(3)**2
        if (ds2 > 1.0e-30_realType) then
            invDs = one / sqrt(ds2)
            es = dx * invDs
            invDsd = -invDs * invDs * dot_product(es, dxd)
            esd = invDs * (dxd - dot_product(es, dxd) * es)
        else
            invDs = zero; invDsd = zero
            es = zero; esd = zero
        end if

        if (viscApprox) then
            do c = 1, 3
                G(c, :) = (vcR(c) - vcL(c)) * invDs * es
                Gd(c, :) = ((vcRd(c) - vcLd(c)) * invDs + (vcR(c) - vcL(c)) * invDsd) * es &
                         + (vcR(c) - vcL(c)) * invDs * esd
            end do
            qg = -(aaR - aaL) * invDs * es
            qgd = -((aaRd - aaLd) * invDs + (aaR - aaL) * invDsd) * es - (aaR - aaL) * invDs * esd
        else
            G = half * (gL + gR); Gd = half * (gLd + gRd)
            qg = -half * (gaL + gaR); qgd = -half * (gaLd + gaRd)
            if (invDs > zero) then
                do c = 1, 3
                    corr = dot_product(G(c, :), es) - (vcR(c) - vcL(c)) * invDs
                    corrd = dot_product(Gd(c, :), es) + dot_product(G(c, :), esd) &
                          - (vcRd(c) - vcLd(c)) * invDs - (vcR(c) - vcL(c)) * invDsd
                    G(c, :) = G(c, :) - corr * es
                    Gd(c, :) = Gd(c, :) - corrd * es - corr * esd
                end do
                corr = dot_product(qg, es) + (aaR - aaL) * invDs
                corrd = dot_product(qgd, es) + dot_product(qg, esd) &
                      + (aaRd - aaLd) * invDs + (aaR - aaL) * invDsd
                qg = qg - corr * es
                qgd = qgd - corrd * es - corr * esd
            end if
        end if

        fracDiv = two * third * (G(1, 1) + G(2, 2) + G(3, 3))
        fracDivd = two * third * (Gd(1, 1) + Gd(2, 2) + Gd(3, 3))
        tauxx = mut * (two * G(1, 1) - fracDiv); tauxxd = mutd * (two * G(1, 1) - fracDiv) + mut * (two * Gd(1, 1) - fracDivd)
        tauyy = mut * (two * G(2, 2) - fracDiv); tauyyd = mutd * (two * G(2, 2) - fracDiv) + mut * (two * Gd(2, 2) - fracDivd)
        tauzz = mut * (two * G(3, 3) - fracDiv); tauzzd = mutd * (two * G(3, 3) - fracDiv) + mut * (two * Gd(3, 3) - fracDivd)
        tauxy = mut * (G(1, 2) + G(2, 1)); tauxyd = mutd * (G(1, 2) + G(2, 1)) + mut * (Gd(1, 2) + Gd(2, 1))
        tauxz = mut * (G(1, 3) + G(3, 1)); tauxzd = mutd * (G(1, 3) + G(3, 1)) + mut * (Gd(1, 3) + Gd(3, 1))
        tauyz = mut * (G(2, 3) + G(3, 2)); tauyzd = mutd * (G(2, 3) + G(3, 2)) + mut * (Gd(2, 3) + Gd(3, 2))

        qx = heatCoef * qg(1); qxd = heatCoefd * qg(1) + heatCoef * qgd(1)
        qy = heatCoef * qg(2); qyd = heatCoefd * qg(2) + heatCoef * qgd(2)
        qz = heatCoef * qg(3); qzd = heatCoefd * qg(3) + heatCoef * qgd(3)

        ubar = half * (vcL(1) + vcR(1)); ubard = half * (vcLd(1) + vcRd(1))
        vbar = half * (vcL(2) + vcR(2)); vbard = half * (vcLd(2) + vcRd(2))
        wbar = half * (vcL(3) + vcR(3)); wbard = half * (vcLd(3) + vcRd(3))

        fVisc(1) = tauxx * sVec(1) + tauxy * sVec(2) + tauxz * sVec(3)
        fViscd(1) = tauxxd * sVec(1) + tauxx * sVecd(1) + tauxyd * sVec(2) + tauxy * sVecd(2) + tauxzd * sVec(3) + tauxz * sVecd(3)
        fVisc(2) = tauxy * sVec(1) + tauyy * sVec(2) + tauyz * sVec(3)
        fViscd(2) = tauxyd * sVec(1) + tauxy * sVecd(1) + tauyyd * sVec(2) + tauyy * sVecd(2) + tauyzd * sVec(3) + tauyz * sVecd(3)
        fVisc(3) = tauxz * sVec(1) + tauyz * sVec(2) + tauzz * sVec(3)
        fViscd(3) = tauxzd * sVec(1) + tauxz * sVecd(1) + tauyzd * sVec(2) + tauyz * sVecd(2) + tauzzd * sVec(3) + tauzz * sVecd(3)

        e1 = ubar * tauxx + vbar * tauxy + wbar * tauxz - qx
        e2 = ubar * tauxy + vbar * tauyy + wbar * tauyz - qy
        e3 = ubar * tauxz + vbar * tauyz + wbar * tauzz - qz
        e1d = ubard * tauxx + ubar * tauxxd + vbard * tauxy + vbar * tauxyd + wbard * tauxz + wbar * tauxzd - qxd
        e2d = ubard * tauxy + ubar * tauxyd + vbard * tauyy + vbar * tauyyd + wbard * tauyz + wbar * tauyzd - qyd
        e3d = ubard * tauxz + ubar * tauxzd + vbard * tauyz + vbar * tauyzd + wbard * tauzz + wbar * tauzzd - qzd
        fVisc(4) = e1 * sVec(1) + e2 * sVec(2) + e3 * sVec(3)
        fViscd(4) = e1d * sVec(1) + e1 * sVecd(1) + e2d * sVec(2) + e2 * sVecd(2) + e3d * sVec(3) + e3 * sVecd(3)
    end subroutine evalFacetViscousFlux_d

    subroutine evalFacetViscousFlux_b(vcL, vcLb, aaL, aaLb, rlvL, rlvLb, revL, revLb, gamL, gamLb, &
                                      xcL, xcLb, gL, gLb, gaL, gaLb, &
                                      vcR, vcRb, aaR, aaRb, rlvR, rlvRb, revR, revRb, gamR, gamRb, &
                                      xcR, xcRb, gR, gRb, gaR, gaRb, &
                                      sVec, sVecb, rFilIn, eddyModelIn, prLam, prTurb, &
                                      viscApprox, fViscb)
        implicit none
        real(kind=realType), intent(in) :: vcL(3), aaL, rlvL, revL, gamL, xcL(3), gL(3, 3), gaL(3)
        real(kind=realType), intent(in) :: vcR(3), aaR, rlvR, revR, gamR, xcR(3), gR(3, 3), gaR(3)
        real(kind=realType), intent(in) :: sVec(3), rFilIn, prLam, prTurb, fViscb(4)
        logical, intent(in) :: eddyModelIn, viscApprox
        real(kind=realType), intent(inout) :: vcLb(3), aaLb, rlvLb, revLb, gamLb, xcLb(3), gLb(3, 3), gaLb(3)
        real(kind=realType), intent(inout) :: vcRb(3), aaRb, rlvRb, revRb, gamRb, xcRb(3), gRb(3, 3), gaRb(3)
        real(kind=realType), intent(inout) :: sVecb(3)

        real(kind=realType) :: mul, mue, mut, gamAvg, gm1, heatCoef
        real(kind=realType) :: G0(3, 3), G(3, 3), qg0(3), qg(3), dx(3), ds2, invDs, es(3)
        real(kind=realType) :: corrV(3), corrQ, fracDiv
        real(kind=realType) :: tauxx, tauyy, tauzz, tauxy, tauxz, tauyz, ubar, vbar, wbar, qx, qy, qz, e1, e2, e3
        ! Adjoints
        real(kind=realType) :: mulb, mueb, mutb, gm1b, heatCoefb
        real(kind=realType) :: Gb(3, 3), qgb(3), dxb(3), invDsb, esb(3), corrb, fracDivb
        real(kind=realType) :: tauxxb, tauyyb, tauzzb, tauxyb, tauxzb, tauyzb, ubarb, vbarb, wbarb
        real(kind=realType) :: qxb, qyb, qzb, e1b, e2b, e3b, dv, daa
        integer(kind=intType) :: c

        ! Forward recompute
        mul = half * rFilIn * (rlvL + rlvR)
        if (eddyModelIn) then
            mue = half * rFilIn * (revL + revR)
        else
            mue = zero
        end if
        mut = mul + mue
        gamAvg = half * (gamL + gamR)
        gm1 = max(gamAvg - one, 1.0e-6_realType)
        heatCoef = mul / (prLam * gm1) + mue / (prTurb * gm1)

        dx = xcR - xcL
        ds2 = dx(1)**2 + dx(2)**2 + dx(3)**2
        if (ds2 > 1.0e-30_realType) then
            invDs = one / sqrt(ds2)
            es = dx * invDs
        else
            invDs = zero; es = zero
        end if

        if (viscApprox) then
            do c = 1, 3
                G(c, :) = (vcR(c) - vcL(c)) * invDs * es
            end do
            qg = -(aaR - aaL) * invDs * es
        else
            G0 = half * (gL + gR)
            qg0 = -half * (gaL + gaR)
            G = G0; qg = qg0
            if (invDs > zero) then
                do c = 1, 3
                    corrV(c) = dot_product(G0(c, :), es) - (vcR(c) - vcL(c)) * invDs
                    G(c, :) = G0(c, :) - corrV(c) * es
                end do
                corrQ = dot_product(qg0, es) + (aaR - aaL) * invDs
                qg = qg0 - corrQ * es
            end if
        end if

        fracDiv = two * third * (G(1, 1) + G(2, 2) + G(3, 3))
        tauxx = mut * (two * G(1, 1) - fracDiv)
        tauyy = mut * (two * G(2, 2) - fracDiv)
        tauzz = mut * (two * G(3, 3) - fracDiv)
        tauxy = mut * (G(1, 2) + G(2, 1))
        tauxz = mut * (G(1, 3) + G(3, 1))
        tauyz = mut * (G(2, 3) + G(3, 2))
        qx = heatCoef * qg(1); qy = heatCoef * qg(2); qz = heatCoef * qg(3)
        ubar = half * (vcL(1) + vcR(1)); vbar = half * (vcL(2) + vcR(2)); wbar = half * (vcL(3) + vcR(3))
        e1 = ubar * tauxx + vbar * tauxy + wbar * tauxz - qx
        e2 = ubar * tauxy + vbar * tauyy + wbar * tauyz - qy
        e3 = ubar * tauxz + vbar * tauyz + wbar * tauzz - qz

        ! Reverse pass
        e1b = sVec(1) * fViscb(4); e2b = sVec(2) * fViscb(4); e3b = sVec(3) * fViscb(4)
        sVecb(1) = sVecb(1) + tauxx * fViscb(1) + tauxy * fViscb(2) + tauxz * fViscb(3) + e1 * fViscb(4)
        sVecb(2) = sVecb(2) + tauxy * fViscb(1) + tauyy * fViscb(2) + tauyz * fViscb(3) + e2 * fViscb(4)
        sVecb(3) = sVecb(3) + tauxz * fViscb(1) + tauyz * fViscb(2) + tauzz * fViscb(3) + e3 * fViscb(4)

        tauxxb = sVec(1) * fViscb(1) + ubar * e1b
        tauyyb = sVec(2) * fViscb(2) + vbar * e2b
        tauzzb = sVec(3) * fViscb(3) + wbar * e3b
        tauxyb = sVec(2) * fViscb(1) + sVec(1) * fViscb(2) + vbar * e1b + ubar * e2b
        tauxzb = sVec(3) * fViscb(1) + sVec(1) * fViscb(3) + wbar * e1b + ubar * e3b
        tauyzb = sVec(3) * fViscb(2) + sVec(2) * fViscb(3) + wbar * e2b + vbar * e3b

        ubarb = tauxx * e1b + tauxy * e2b + tauxz * e3b
        vbarb = tauxy * e1b + tauyy * e2b + tauyz * e3b
        wbarb = tauxz * e1b + tauyz * e2b + tauzz * e3b
        vcLb(1) = vcLb(1) + half * ubarb; vcRb(1) = vcRb(1) + half * ubarb
        vcLb(2) = vcLb(2) + half * vbarb; vcRb(2) = vcRb(2) + half * vbarb
        vcLb(3) = vcLb(3) + half * wbarb; vcRb(3) = vcRb(3) + half * wbarb

        qxb = -e1b; qyb = -e2b; qzb = -e3b
        heatCoefb = qg(1) * qxb + qg(2) * qyb + qg(3) * qzb
        qgb = (/heatCoef * qxb, heatCoef * qyb, heatCoef * qzb/)

        mutb = (two * G(1, 1) - fracDiv) * tauxxb + (two * G(2, 2) - fracDiv) * tauyyb &
             + (two * G(3, 3) - fracDiv) * tauzzb + (G(1, 2) + G(2, 1)) * tauxyb &
             + (G(1, 3) + G(3, 1)) * tauxzb + (G(2, 3) + G(3, 2)) * tauyzb
        fracDivb = -mut * (tauxxb + tauyyb + tauzzb)
        Gb = zero
        Gb(1, 1) = two * mut * tauxxb + two * third * fracDivb
        Gb(2, 2) = two * mut * tauyyb + two * third * fracDivb
        Gb(3, 3) = two * mut * tauzzb + two * third * fracDivb
        Gb(1, 2) = mut * tauxyb; Gb(2, 1) = mut * tauxyb
        Gb(1, 3) = mut * tauxzb; Gb(3, 1) = mut * tauxzb
        Gb(2, 3) = mut * tauyzb; Gb(3, 2) = mut * tauyzb

        invDsb = zero; esb = zero
        if (viscApprox) then
            daa = aaR - aaL
            aaRb = aaRb - invDs * dot_product(es, qgb)
            aaLb = aaLb + invDs * dot_product(es, qgb)
            invDsb = invDsb - daa * dot_product(es, qgb)
            esb = esb - daa * invDs * qgb
            do c = 1, 3
                dv = vcR(c) - vcL(c)
                vcRb(c) = vcRb(c) + invDs * dot_product(es, Gb(c, :))
                vcLb(c) = vcLb(c) - invDs * dot_product(es, Gb(c, :))
                invDsb = invDsb + dv * dot_product(es, Gb(c, :))
                esb = esb + dv * invDs * Gb(c, :)
            end do
        else
            if (invDs > zero) then
                ! Reverse qg = qg0 - corrQ * es
                corrb = -dot_product(es, qgb)
                esb = esb - corrQ * qgb
                qgb = qgb + corrb * es
                esb = esb + corrb * qg0
                aaRb = aaRb + invDs * corrb
                aaLb = aaLb - invDs * corrb
                invDsb = invDsb + (aaR - aaL) * corrb

                ! Reverse G(c, :) = G0(c, :) - corrV(c) * es
                do c = 1, 3
                    corrb = -dot_product(es, Gb(c, :))
                    esb = esb - corrV(c) * Gb(c, :)
                    Gb(c, :) = Gb(c, :) + corrb * es
                    esb = esb + corrb * G0(c, :)
                    vcRb(c) = vcRb(c) - invDs * corrb
                    vcLb(c) = vcLb(c) + invDs * corrb
                    invDsb = invDsb - (vcR(c) - vcL(c)) * corrb
                end do
            end if
            gaLb = gaLb - half * qgb
            gaRb = gaRb - half * qgb
            gLb = gLb + half * Gb
            gRb = gRb + half * Gb
        end if

        if (ds2 > 1.0e-30_realType) then
            dxb = invDs * (esb - dot_product(es, esb) * es) - (invDs * invDs * invDsb) * es
            xcRb = xcRb + dxb
            xcLb = xcLb - dxb
        end if

        mulb = mutb + heatCoefb / (prLam * gm1)
        mueb = mutb + heatCoefb / (prTurb * gm1)
        gm1b = -(heatCoef / gm1) * heatCoefb
        if (gamAvg - one > 1.0e-6_realType) then
            gamLb = gamLb + half * gm1b
            gamRb = gamRb + half * gm1b
        end if
        if (eddyModelIn) then
            revLb = revLb + half * rFilIn * mueb
            revRb = revRb + half * rFilIn * mueb
        end if
        rlvLb = rlvLb + half * rFilIn * mulb
        rlvRb = rlvRb + half * rFilIn * mulb
    end subroutine evalFacetViscousFlux_b

    ! =========================================================================
    ! Strictly Conservative Supermesh-Facet Flux AD (Forward & Reverse)
    ! =========================================================================

    subroutine addConservativeGGIFluxes_d(level, dissApprox, viscApprox, rFilIn)
        use block, only: flowDoms, flowDomsd
        use cgnsGrid, only: cgnsDoms
        use communication, only: adflow_comm_world, myID, nProc
        use flowVarRefState, only: nwf, viscous, eddyModel, timeRef, timeRefd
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
        integer, parameter :: nBuf = 54 ! 27 primal + 27 tangent
        integer :: ierr, nReq, p
        integer, allocatable :: reqs(:), statuses(:, :)
        integer(kind=intType) :: sps, u, f, m, blk, cgBlk, slot, off, i1, j1, k1, i2, j2, k2
        real(kind=realType), allocatable :: sendBuf(:), recvBuf(:)
        real(kind=realType) :: stL(nPack), stLd(nPack), stR(nPack), stRd(nPack), rotM(3, 3), shiftV(3)
        real(kind=realType) :: wL(5), wLd(5), wR(5), wRd(5), vcL(3), vcLd(3), vcR(3), vcRd(3), xcL(3), xcLd(3), xcR(3), xcRd(3)
        real(kind=realType) :: gL(3, 3), gLd(3, 3), gR(3, 3), gRd(3, 3), gRrot(3, 3), gRrotd(3, 3)
        real(kind=realType) :: gaL(3), gaLd(3), gaR(3), gaRd(3), gaRrot(3), gaRrotd(3)
        real(kind=realType) :: gamL, gamLd, gamR, gamRd, rlvL, rlvLd, rlvR, rlvRd, revL, revLd, revR, revRd, aaL, aaLd, aaR, aaRd
        real(kind=realType) :: sVec(3), sVecd(3), xFac(3), xFacd(3), dS(3), dSd(3)
        real(kind=realType) :: rotCenterBlk(3), rotRateBlk(3), rotRateBlkd(3), xxc(3), xxcd(3), vGrid(3), vGridd(3)
        real(kind=realType) :: sFace, sFaced, fInv(5), fInvd(5), fVisc(4), fViscd(4), fTot(5), fTotd(5), rblank
        logical :: useSecondOrder, doVisc, isMoving, hasGeomD

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return
        if (.not. ggiLevels(level)%conservativeFlux) return

        useSecondOrder = (.not. dissApprox) .and. (level == groundLevel) .and. &
                         ((spaceDiscr /= upwind) .or. (limiter /= firstOrder))
        doVisc = viscous .and. (abs(rFilIn) > thresholdReal)
        hasGeomD = ggiLevels(level)%derivAllocated

        allocate (sendBuf(max(1_intType, nBuf * ggiLevels(level)%nSendSlots)), &
                  recvBuf(max(1_intType, nBuf * ggiLevels(level)%nRecvSlots)), &
                  reqs(2 * nProc), statuses(MPI_STATUS_SIZE, 2 * nProc))

        spectralLoop: do sps = 1, nTimeIntervalsSpectral

            do u = 1, ggiLevels(level)%nSendSlots
                off = nBuf * (u - 1)
                call packCellFluxState_d(ggiLevels(level)%sendBlock(u), level, sps, &
                                         ggiLevels(level)%sendInt1(:, u), &
                                         ggiLevels(level)%sendInt2(:, u), &
                                         ggiLevels(level)%sendHalo1(:, u), &
                                         useSecondOrder, doVisc, &
                                         sendBuf(off + 1:off + nPack), &
                                         sendBuf(off + nPack + 1:off + nBuf))
            end do

            nReq = 0
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%recvCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_irecv(recvBuf(nBuf * ggiLevels(level)%recvDispls(p) + 1), &
                                   int(nBuf * ggiLevels(level)%recvCounts(p)), adflow_real, &
                                   p, 7210 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%sendCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_isend(sendBuf(nBuf * ggiLevels(level)%sendDispls(p) + 1), &
                                   int(nBuf * ggiLevels(level)%sendCounts(p)), adflow_real, &
                                   p, 7210 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            if (ggiLevels(level)%sendCounts(myID) > 0) then
                i1 = nBuf * ggiLevels(level)%sendDispls(myID)
                i2 = nBuf * ggiLevels(level)%recvDispls(myID)
                j1 = nBuf * ggiLevels(level)%sendCounts(myID)
                recvBuf(i2 + 1:i2 + j1) = sendBuf(i1 + 1:i1 + j1)
            end if
            if (nReq > 0) then
                call mpi_waitall(nReq, reqs(1:nReq), statuses(:, 1:nReq), ierr)
            end if

            do f = 1, ggiLevels(level)%nRecvFaces
                blk = ggiLevels(level)%recvBlock(f)
                i1 = ggiLevels(level)%recvInt1(1, f)
                j1 = ggiLevels(level)%recvInt1(2, f)
                k1 = ggiLevels(level)%recvInt1(3, f)

                rblank = max(real(flowDoms(blk, level, sps)%iblank(i1, j1, k1), realType), zero)
                if (rblank <= zero) cycle

                call packCellFluxState_d(blk, level, sps, &
                                         ggiLevels(level)%recvInt1(:, f), &
                                         ggiLevels(level)%recvInt2(:, f), &
                                         ggiLevels(level)%recvHalo1(:, f), &
                                         useSecondOrder, doVisc, stL, stLd)

                wL = stL(1:5); wLd = stLd(1:5)
                gamL = stL(6); gamLd = stLd(6)
                rlvL = stL(7); rlvLd = stLd(7)
                revL = stL(8); revLd = stLd(8)
                vcL = stL(9:11); vcLd = stLd(9:11)
                aaL = stL(12); aaLd = stLd(12)
                xcL = stL(13:15); xcLd = stLd(13:15)
                if (doVisc) then
                    gL(1, :) = stL(16:18); gL(2, :) = stL(19:21); gL(3, :) = stL(22:24); gaL = stL(25:27)
                    gLd(1, :) = stLd(16:18); gLd(2, :) = stLd(19:21); gLd(3, :) = stLd(22:24); gaLd = stLd(25:27)
                end if

                isMoving = flowDoms(blk, level, sps)%addGridVelocities
                if (isMoving) then
                    cgBlk = flowDoms(blk, level, sps)%cgnsBlockID
                    rotCenterBlk = cgnsDoms(cgBlk)%rotCenter
                    rotRateBlk = timeRef * cgnsDoms(cgBlk)%rotRate
                    rotRateBlkd = timeRefd * cgnsDoms(cgBlk)%rotRate
                end if

                fTot = zero; fTotd = zero

                do m = ggiLevels(level)%facetStart(f), ggiLevels(level)%facetEnd(f)
                    slot = ggiLevels(level)%facetRecvSlot(m)
                    off = nBuf * (slot - 1)
                    stR = recvBuf(off + 1:off + nPack)
                    stRd = recvBuf(off + nPack + 1:off + nBuf)

                    wR = stR(1:5); wRd = stRd(1:5)
                    gamR = stR(6); gamRd = stRd(6)
                    rlvR = stR(7); rlvRd = stRd(7)
                    revR = stR(8); revRd = stRd(8)
                    vcR = stR(9:11); vcRd = stRd(9:11)
                    aaR = stR(12); aaRd = stRd(12)
                    xcR = stR(13:15); xcRd = stRd(13:15)
                    if (doVisc) then
                        gR(1, :) = stR(16:18); gR(2, :) = stR(19:21); gR(3, :) = stR(22:24); gaR = stR(25:27)
                        gRd(1, :) = stRd(16:18); gRd(2, :) = stRd(19:21); gRd(3, :) = stRd(22:24); gaRd = stRd(25:27)
                    end if

                    if (ggiLevels(level)%facetPeriodic(m)) then
                        rotM = ggiLevels(level)%facetRot(:, :, m)
                        shiftV = ggiLevels(level)%facetShift(:, m)
                        wR(2:4) = matmul(rotM, wR(2:4)); wRd(2:4) = matmul(rotM, wRd(2:4))
                        vcR = matmul(rotM, vcR); vcRd = matmul(rotM, vcRd)
                        xcR = matmul(rotM, xcR) + shiftV; xcRd = matmul(rotM, xcRd)
                        if (doVisc) then
                            gRrot = matmul(rotM, matmul(gR, transpose(rotM)))
                            gRrotd = matmul(rotM, matmul(gRd, transpose(rotM)))
                            gaRrot = matmul(rotM, gaR); gaRrotd = matmul(rotM, gaRd)
                        end if
                    else
                        if (doVisc) then
                            gRrot = gR; gRrotd = gRd
                            gaRrot = gaR; gaRrotd = gaRd
                        end if
                    end if

                    sVec = ggiLevels(level)%facetS(:, m)
                    xFac = ggiLevels(level)%facetX(:, m)
                    if (hasGeomD) then
                        sVecd = ggiLevels(level)%facetSd(:, m)
                        xFacd = ggiLevels(level)%facetXd(:, m)
                    else
                        sVecd = zero; xFacd = zero
                    end if

                    if (isMoving) then
                        xxc = xFac - rotCenterBlk; xxcd = xFacd
                        vGrid(1) = rotRateBlk(2) * xxc(3) - rotRateBlk(3) * xxc(2)
                        vGrid(2) = rotRateBlk(3) * xxc(1) - rotRateBlk(1) * xxc(3)
                        vGrid(3) = rotRateBlk(1) * xxc(2) - rotRateBlk(2) * xxc(1)
                        vGridd(1) = rotRateBlkd(2) * xxc(3) + rotRateBlk(2) * xxcd(3) &
                                  - rotRateBlkd(3) * xxc(2) - rotRateBlk(3) * xxcd(2)
                        vGridd(2) = rotRateBlkd(3) * xxc(1) + rotRateBlk(3) * xxcd(1) &
                                  - rotRateBlkd(1) * xxc(3) - rotRateBlk(1) * xxcd(3)
                        vGridd(3) = rotRateBlkd(1) * xxc(2) + rotRateBlk(1) * xxcd(2) &
                                  - rotRateBlkd(2) * xxc(1) - rotRateBlk(2) * xxcd(1)
                        sFace = dot_product(vGrid, sVec)
                        sFaced = dot_product(vGridd, sVec) + dot_product(vGrid, sVecd)
                    else
                        sFace = zero; sFaced = zero
                    end if

                    call evalFacetRoeFlux_d(wL, wLd, gamL, gamLd, wR, wRd, gamR, gamRd, &
                                            sVec, sVecd, sFace, sFaced, rFilIn, fInv, fInvd)
                    fTot = fTot + fInv
                    fTotd = fTotd + fInvd

                    if (doVisc) then
                        call evalFacetViscousFlux_d(vcL, vcLd, aaL, aaLd, rlvL, rlvLd, revL, revLd, gamL, gamLd, &
                                                    xcL, xcLd, gL, gLd, gaL, gaLd, &
                                                    vcR, vcRd, aaR, aaRd, rlvR, rlvRd, revR, revRd, gamR, gamRd, &
                                                    xcR, xcRd, gRrot, gRrotd, gaRrot, gaRrotd, &
                                                    sVec, sVecd, rFilIn, eddyModel, prandtl, prandtlTurb, &
                                                    viscApprox, fVisc, fViscd)
                        fTot(2:5) = fTot(2:5) - fVisc(1:4)
                        fTotd(2:5) = fTotd(2:5) - fViscd(1:4)
                    end if
                end do

                dS = ggiLevels(level)%recvResidualS(:, f)
                if (hasGeomD) then
                    dSd = ggiLevels(level)%recvResidualSd(:, f)
                else
                    dSd = zero
                end if
                if (sum(dS**2) > 1.0e-36_realType) then
                    if (isMoving) then
                        xxc = ggiLevels(level)%recvFaceCenter(:, f) - rotCenterBlk
                        if (hasGeomD) then
                            xxcd = ggiLevels(level)%recvFaceCenterd(:, f)
                        else
                            xxcd = zero
                        end if
                        vGrid(1) = rotRateBlk(2) * xxc(3) - rotRateBlk(3) * xxc(2)
                        vGrid(2) = rotRateBlk(3) * xxc(1) - rotRateBlk(1) * xxc(3)
                        vGrid(3) = rotRateBlk(1) * xxc(2) - rotRateBlk(2) * xxc(1)
                        vGridd(1) = rotRateBlkd(2) * xxc(3) + rotRateBlk(2) * xxcd(3) &
                                  - rotRateBlkd(3) * xxc(2) - rotRateBlk(3) * xxcd(2)
                        vGridd(2) = rotRateBlkd(3) * xxc(1) + rotRateBlk(3) * xxcd(1) &
                                  - rotRateBlkd(1) * xxc(3) - rotRateBlk(1) * xxcd(3)
                        vGridd(3) = rotRateBlkd(1) * xxc(2) + rotRateBlk(1) * xxcd(2) &
                                  - rotRateBlkd(2) * xxc(1) - rotRateBlk(2) * xxcd(1)
                        sFace = dot_product(vGrid, dS)
                        sFaced = dot_product(vGridd, dS) + dot_product(vGrid, dSd)
                    else
                        sFace = zero; sFaced = zero
                    end if
                    if (ggiLevels(level)%facetEnd(f) >= ggiLevels(level)%facetStart(f)) then
                        call evalFacetRoeFlux_d(wL, wLd, gamL, gamLd, wL, wLd, gamL, gamLd, &
                                                dS, dSd, sFace, sFaced, rFilIn, fInv, fInvd)
                    else
                        i2 = ggiLevels(level)%recvHalo1(1, f)
                        j2 = ggiLevels(level)%recvHalo1(2, f)
                        k2 = ggiLevels(level)%recvHalo1(3, f)
                        wR = (/flowDoms(blk, level, sps)%w(i2, j2, k2, irho), &
                               flowDoms(blk, level, sps)%w(i2, j2, k2, ivx), &
                               flowDoms(blk, level, sps)%w(i2, j2, k2, ivy), &
                               flowDoms(blk, level, sps)%w(i2, j2, k2, ivz), &
                               flowDoms(blk, level, sps)%p(i2, j2, k2)/)
                        wRd = (/flowDomsd(blk, level, sps)%w(i2, j2, k2, irho), &
                                flowDomsd(blk, level, sps)%w(i2, j2, k2, ivx), &
                                flowDomsd(blk, level, sps)%w(i2, j2, k2, ivy), &
                                flowDomsd(blk, level, sps)%w(i2, j2, k2, ivz), &
                                flowDomsd(blk, level, sps)%p(i2, j2, k2)/)
                        gamR = flowDoms(blk, level, sps)%gamma(i2, j2, k2)
                        gamRd = flowDomsd(blk, level, sps)%gamma(i2, j2, k2)
                        call evalFacetRoeFlux_d(wL, wLd, gamL, gamLd, wR, wRd, gamR, gamRd, &
                                                dS, dSd, sFace, sFaced, rFilIn, fInv, fInvd)
                    end if
                    fTot = fTot + fInv
                    fTotd = fTotd + fInvd
                end if

                flowDoms(blk, level, sps)%dw(i1, j1, k1, 1:nwf) = &
                    flowDoms(blk, level, sps)%dw(i1, j1, k1, 1:nwf) + fTot(1:nwf) * rblank
                flowDomsd(blk, level, sps)%dw(i1, j1, k1, 1:nwf) = &
                    flowDomsd(blk, level, sps)%dw(i1, j1, k1, 1:nwf) + fTotd(1:nwf) * rblank
            end do

        end do spectralLoop

        deallocate (sendBuf, recvBuf, reqs, statuses)
    end subroutine addConservativeGGIFluxes_d

    subroutine addConservativeGGIFluxes_b(level, dissApprox, viscApprox, rFilIn, useSpatial)
        use block, only: flowDoms, flowDomsd
        use cgnsGrid, only: cgnsDoms
        use communication, only: adflow_comm_world, myID, nProc
        use flowVarRefState, only: nwf, viscous, eddyModel, timeRef, timeRefd
        use ggiCommData, only: ggiLevels, ggiInitialized
        use ggiInterface, only: packCellFluxState
        use inputDiscretization, only: spaceDiscr, limiter
        use inputPhysics, only: prandtl, prandtlTurb
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use iteration, only: groundLevel
        implicit none

        integer(kind=intType), intent(in) :: level
        logical, intent(in) :: dissApprox, viscApprox
        real(kind=realType), intent(in) :: rFilIn
        logical, intent(in), optional :: useSpatial

        integer, parameter :: nPack = 27
        integer :: ierr, nReq, p
        integer, allocatable :: reqs(:), statuses(:, :)
        integer(kind=intType) :: sps, u, f, m, blk, cgBlk, slot, off, i1, j1, k1, i2, j2, k2
        real(kind=realType), allocatable :: sendBuf(:), recvBuf(:), recvBufb(:), sendBufb(:)
        real(kind=realType) :: stL(nPack), stLb(nPack), stR(nPack), stRb(nPack), rotM(3, 3), rotMT(3, 3), shiftV(3)
        real(kind=realType) :: wL(5), wLb(5), wR(5), wRb(5), vcL(3), vcLb(3), vcR(3), vcRb(3), xcL(3), xcLb(3), xcR(3), xcRb(3)
        real(kind=realType) :: gL(3, 3), gLb(3, 3), gR(3, 3), gRb(3, 3), gRrot(3, 3), gRrotb(3, 3)
        real(kind=realType) :: gaL(3), gaLb(3), gaR(3), gaRb(3), gaRrot(3), gaRrotb(3)
        real(kind=realType) :: gamL, gamLb, gamR, gamRb, rlvL, rlvLb, rlvR, rlvRb, revL, revLb, revR, revRb, aaL, aaLb, aaR, aaRb
        real(kind=realType) :: sVec(3), sVecb(3), xFac(3), dS(3), dSb(3)
        real(kind=realType) :: rotCenterBlk(3), rotRateBlk(3), rotRateBlkb(3), xxc(3), xxcb(3), vGrid(3), vGridb(3)
        real(kind=realType) :: sFace, sFaceb, fTotb(5), fViscb(4), rblank
        logical :: useSecondOrder, doVisc, isMoving, doSpatial

        if (.not. ggiInitialized) return
        if (.not. allocated(ggiLevels)) return
        if (level < 1 .or. level > size(ggiLevels)) return
        if (.not. ggiLevels(level)%active) return
        if (.not. ggiLevels(level)%conservativeFlux) return

        useSecondOrder = (.not. dissApprox) .and. (level == groundLevel) .and. &
                         ((spaceDiscr /= upwind) .or. (limiter /= firstOrder))
        doVisc = viscous .and. (abs(rFilIn) > thresholdReal)
        doSpatial = ggiLevels(level)%derivAllocated
        if (present(useSpatial)) doSpatial = doSpatial .and. useSpatial

        allocate (sendBuf(max(1_intType, nPack * ggiLevels(level)%nSendSlots)), &
                  recvBuf(max(1_intType, nPack * ggiLevels(level)%nRecvSlots)), &
                  recvBufb(max(1_intType, nPack * ggiLevels(level)%nRecvSlots)), &
                  sendBufb(max(1_intType, nPack * ggiLevels(level)%nSendSlots)), &
                  reqs(2 * nProc), statuses(MPI_STATUS_SIZE, 2 * nProc))

        spectralLoop: do sps = 1, nTimeIntervalsSpectral

            ! 1. Forward pack + exchange of primal donor flux states (needed to linearize fluxes)
            do u = 1, ggiLevels(level)%nSendSlots
                off = nPack * (u - 1)
                call packCellFluxState(ggiLevels(level)%sendBlock(u), level, sps, &
                                       ggiLevels(level)%sendInt1(:, u), &
                                       ggiLevels(level)%sendInt2(:, u), &
                                       ggiLevels(level)%sendHalo1(:, u), &
                                       useSecondOrder, doVisc, sendBuf(off + 1:off + nPack))
            end do

            nReq = 0
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%recvCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_irecv(recvBuf(nPack * ggiLevels(level)%recvDispls(p) + 1), &
                                   int(nPack * ggiLevels(level)%recvCounts(p)), adflow_real, &
                                   p, 7220 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%sendCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_isend(sendBuf(nPack * ggiLevels(level)%sendDispls(p) + 1), &
                                   int(nPack * ggiLevels(level)%sendCounts(p)), adflow_real, &
                                   p, 7220 + level, ADflow_comm_world, reqs(nReq), ierr)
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

            ! 2. Reverse facet flux evaluation on local receiver faces
            recvBufb = zero
            do f = 1, ggiLevels(level)%nRecvFaces
                blk = ggiLevels(level)%recvBlock(f)
                i1 = ggiLevels(level)%recvInt1(1, f)
                j1 = ggiLevels(level)%recvInt1(2, f)
                k1 = ggiLevels(level)%recvInt1(3, f)

                rblank = max(real(flowDoms(blk, level, sps)%iblank(i1, j1, k1), realType), zero)
                if (rblank <= zero) cycle

                fTotb = zero
                fTotb(1:nwf) = flowDomsd(blk, level, sps)%dw(i1, j1, k1, 1:nwf) * rblank
                if (sum(abs(fTotb)) == zero) cycle

                call packCellFluxState(blk, level, sps, &
                                       ggiLevels(level)%recvInt1(:, f), &
                                       ggiLevels(level)%recvInt2(:, f), &
                                       ggiLevels(level)%recvHalo1(:, f), &
                                       useSecondOrder, doVisc, stL)

                wL = stL(1:5); gamL = stL(6); rlvL = stL(7); revL = stL(8)
                vcL = stL(9:11); aaL = stL(12); xcL = stL(13:15)
                if (doVisc) then
                    gL(1, :) = stL(16:18); gL(2, :) = stL(19:21); gL(3, :) = stL(22:24); gaL = stL(25:27)
                end if

                isMoving = flowDoms(blk, level, sps)%addGridVelocities
                if (isMoving) then
                    cgBlk = flowDoms(blk, level, sps)%cgnsBlockID
                    rotCenterBlk = cgnsDoms(cgBlk)%rotCenter
                    rotRateBlk = timeRef * cgnsDoms(cgBlk)%rotRate
                    rotRateBlkb = zero
                end if

                wLb = zero; gamLb = zero; rlvLb = zero; revLb = zero
                vcLb = zero; aaLb = zero; xcLb = zero; gLb = zero; gaLb = zero

                ! 2a. Reverse GCL closure on dS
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
                    dSb = zero; sFaceb = zero
                    if (ggiLevels(level)%facetEnd(f) >= ggiLevels(level)%facetStart(f)) then
                        wRb = zero; gamRb = zero
                        call evalFacetRoeFlux_b(wL, wLb, gamL, gamLb, wL, wRb, gamL, gamRb, &
                                                dS, dSb, sFace, sFaceb, rFilIn, fTotb)
                        wLb = wLb + wRb
                        gamLb = gamLb + gamRb
                    else
                        i2 = ggiLevels(level)%recvHalo1(1, f)
                        j2 = ggiLevels(level)%recvHalo1(2, f)
                        k2 = ggiLevels(level)%recvHalo1(3, f)
                        wR = (/flowDoms(blk, level, sps)%w(i2, j2, k2, irho), &
                               flowDoms(blk, level, sps)%w(i2, j2, k2, ivx), &
                               flowDoms(blk, level, sps)%w(i2, j2, k2, ivy), &
                               flowDoms(blk, level, sps)%w(i2, j2, k2, ivz), &
                               flowDoms(blk, level, sps)%p(i2, j2, k2)/)
                        gamR = flowDoms(blk, level, sps)%gamma(i2, j2, k2)
                        wRb = zero; gamRb = zero
                        call evalFacetRoeFlux_b(wL, wLb, gamL, gamLb, wR, wRb, gamR, gamRb, &
                                                dS, dSb, sFace, sFaceb, rFilIn, fTotb)
                        flowDomsd(blk, level, sps)%w(i2, j2, k2, irho) = flowDomsd(blk, level, sps)%w(i2, j2, k2, irho) + wRb(1)
                        flowDomsd(blk, level, sps)%w(i2, j2, k2, ivx)  = flowDomsd(blk, level, sps)%w(i2, j2, k2, ivx)  + wRb(2)
                        flowDomsd(blk, level, sps)%w(i2, j2, k2, ivy)  = flowDomsd(blk, level, sps)%w(i2, j2, k2, ivy)  + wRb(3)
                        flowDomsd(blk, level, sps)%w(i2, j2, k2, ivz)  = flowDomsd(blk, level, sps)%w(i2, j2, k2, ivz)  + wRb(4)
                        flowDomsd(blk, level, sps)%p(i2, j2, k2)       = flowDomsd(blk, level, sps)%p(i2, j2, k2)       + wRb(5)
                        flowDomsd(blk, level, sps)%gamma(i2, j2, k2)   = flowDomsd(blk, level, sps)%gamma(i2, j2, k2)   + gamRb
                    end if
                    if (isMoving) then
                        dSb = dSb + sFaceb * vGrid
                        vGridb = sFaceb * dS
                        xxcb(1) = rotRateBlk(3) * vGridb(2) - rotRateBlk(2) * vGridb(3)
                        xxcb(2) = rotRateBlk(1) * vGridb(3) - rotRateBlk(3) * vGridb(1)
                        xxcb(3) = rotRateBlk(2) * vGridb(1) - rotRateBlk(1) * vGridb(2)
                        rotRateBlkb(1) = rotRateBlkb(1) + xxc(2) * vGridb(3) - xxc(3) * vGridb(2)
                        rotRateBlkb(2) = rotRateBlkb(2) + xxc(3) * vGridb(1) - xxc(1) * vGridb(3)
                        rotRateBlkb(3) = rotRateBlkb(3) + xxc(1) * vGridb(2) - xxc(2) * vGridb(1)
                        if (doSpatial) then
                            ggiLevels(level)%recvFaceCenterd(:, f) = ggiLevels(level)%recvFaceCenterd(:, f) + xxcb
                        end if
                    end if
                    if (doSpatial) then
                        ggiLevels(level)%recvResidualSd(:, f) = ggiLevels(level)%recvResidualSd(:, f) + dSb
                    end if
                end if

                ! 2b. Reverse reciprocal supermesh facets
                fViscb = -fTotb(2:5)
                do m = ggiLevels(level)%facetStart(f), ggiLevels(level)%facetEnd(f)
                    slot = ggiLevels(level)%facetRecvSlot(m)
                    off = nPack * (slot - 1)
                    stR = recvBuf(off + 1:off + nPack)

                    wR = stR(1:5); gamR = stR(6); rlvR = stR(7); revR = stR(8)
                    vcR = stR(9:11); aaR = stR(12); xcR = stR(13:15)
                    if (doVisc) then
                        gR(1, :) = stR(16:18); gR(2, :) = stR(19:21); gR(3, :) = stR(22:24); gaR = stR(25:27)
                    end if

                    if (ggiLevels(level)%facetPeriodic(m)) then
                        rotM = ggiLevels(level)%facetRot(:, :, m)
                        rotMT = transpose(rotM)
                        shiftV = ggiLevels(level)%facetShift(:, m)
                        wR(2:4) = matmul(rotM, wR(2:4))
                        vcR = matmul(rotM, vcR)
                        xcR = matmul(rotM, xcR) + shiftV
                        if (doVisc) then
                            gRrot = matmul(rotM, matmul(gR, rotMT))
                            gaRrot = matmul(rotM, gaR)
                        end if
                    else
                        if (doVisc) then
                            gRrot = gR; gaRrot = gaR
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

                    wRb = zero; gamRb = zero; rlvRb = zero; revRb = zero
                    vcRb = zero; aaRb = zero; xcRb = zero; gRrotb = zero; gaRrotb = zero
                    sVecb = zero; sFaceb = zero

                    if (doVisc) then
                        call evalFacetViscousFlux_b(vcL, vcLb, aaL, aaLb, rlvL, rlvLb, revL, revLb, gamL, gamLb, &
                                                    xcL, xcLb, gL, gLb, gaL, gaLb, &
                                                    vcR, vcRb, aaR, aaRb, rlvR, rlvRb, revR, revRb, gamR, gamRb, &
                                                    xcR, xcRb, gRrot, gRrotb, gaRrot, gaRrotb, &
                                                    sVec, sVecb, rFilIn, eddyModel, prandtl, prandtlTurb, &
                                                    viscApprox, fViscb)
                    end if

                    call evalFacetRoeFlux_b(wL, wLb, gamL, gamLb, wR, wRb, gamR, gamRb, &
                                            sVec, sVecb, sFace, sFaceb, rFilIn, fTotb)

                    if (isMoving) then
                        sVecb = sVecb + sFaceb * vGrid
                        vGridb = sFaceb * sVec
                        xxcb(1) = rotRateBlk(3) * vGridb(2) - rotRateBlk(2) * vGridb(3)
                        xxcb(2) = rotRateBlk(1) * vGridb(3) - rotRateBlk(3) * vGridb(1)
                        xxcb(3) = rotRateBlk(2) * vGridb(1) - rotRateBlk(1) * vGridb(2)
                        rotRateBlkb(1) = rotRateBlkb(1) + xxc(2) * vGridb(3) - xxc(3) * vGridb(2)
                        rotRateBlkb(2) = rotRateBlkb(2) + xxc(3) * vGridb(1) - xxc(1) * vGridb(3)
                        rotRateBlkb(3) = rotRateBlkb(3) + xxc(1) * vGridb(2) - xxc(2) * vGridb(1)
                        if (doSpatial) then
                            ggiLevels(level)%facetXd(:, m) = ggiLevels(level)%facetXd(:, m) + xxcb
                        end if
                    end if
                    if (doSpatial) then
                        ggiLevels(level)%facetSd(:, m) = ggiLevels(level)%facetSd(:, m) + sVecb
                    end if

                    if (ggiLevels(level)%facetPeriodic(m)) then
                        wRb(2:4) = matmul(rotMT, wRb(2:4))
                        vcRb = matmul(rotMT, vcRb)
                        xcRb = matmul(rotMT, xcRb)
                        if (doVisc) then
                            gRb = matmul(rotMT, matmul(gRrotb, rotM))
                            gaRb = matmul(rotMT, gaRrotb)
                        end if
                    else
                        if (doVisc) then
                            gRb = gRrotb; gaRb = gaRrotb
                        end if
                    end if

                    stRb = zero
                    stRb(1:5) = wRb
                    stRb(6) = gamRb; stRb(7) = rlvRb; stRb(8) = revRb
                    stRb(9:11) = vcRb; stRb(12) = aaRb; stRb(13:15) = xcRb
                    if (doVisc) then
                        stRb(16:18) = gRb(1, :); stRb(19:21) = gRb(2, :); stRb(22:24) = gRb(3, :)
                        stRb(25:27) = gaRb
                    end if
                    recvBufb(off + 1:off + nPack) = recvBufb(off + 1:off + nPack) + stRb
                end do

                if (isMoving .and. doSpatial) then
                    timeRefd = timeRefd + dot_product(cgnsDoms(cgBlk)%rotRate, rotRateBlkb)
                end if

                stLb = zero
                stLb(1:5) = wLb
                stLb(6) = gamLb; stLb(7) = rlvLb; stLb(8) = revLb
                stLb(9:11) = vcLb; stLb(12) = aaLb; stLb(13:15) = xcLb
                if (doVisc) then
                    stLb(16:18) = gLb(1, :); stLb(19:21) = gLb(2, :); stLb(22:24) = gLb(3, :)
                    stLb(25:27) = gaLb
                end if

                call packCellFluxState_b(blk, level, sps, &
                                         ggiLevels(level)%recvInt1(:, f), &
                                         ggiLevels(level)%recvInt2(:, f), &
                                         ggiLevels(level)%recvHalo1(:, f), &
                                         useSecondOrder, doVisc, doSpatial, stLb)
            end do

            ! 3. Reversed non-blocking MPI exchange (receivers send recvBufb back to senders)
            sendBufb = zero
            nReq = 0
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%sendCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_irecv(sendBufb(nPack * ggiLevels(level)%sendDispls(p) + 1), &
                                   int(nPack * ggiLevels(level)%sendCounts(p)), adflow_real, &
                                   p, 7230 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            do p = 0, nProc - 1
                if (p == myID) cycle
                if (ggiLevels(level)%recvCounts(p) > 0) then
                    nReq = nReq + 1
                    call mpi_isend(recvBufb(nPack * ggiLevels(level)%recvDispls(p) + 1), &
                                   int(nPack * ggiLevels(level)%recvCounts(p)), adflow_real, &
                                   p, 7230 + level, ADflow_comm_world, reqs(nReq), ierr)
                end if
            end do
            if (ggiLevels(level)%sendCounts(myID) > 0) then
                i1 = nPack * ggiLevels(level)%sendDispls(myID)
                i2 = nPack * ggiLevels(level)%recvDispls(myID)
                j1 = nPack * ggiLevels(level)%sendCounts(myID)
                sendBufb(i1 + 1:i1 + j1) = recvBufb(i2 + 1:i2 + j1)
            end if
            if (nReq > 0) then
                call mpi_waitall(nReq, reqs(1:nReq), statuses(:, 1:nReq), ierr)
            end if

            ! 4. Scatter-add donor flux state adjoints into donor cells
            do u = 1, ggiLevels(level)%nSendSlots
                off = nPack * (u - 1)
                if (sum(abs(sendBufb(off + 1:off + nPack))) == zero) cycle
                call packCellFluxState_b(ggiLevels(level)%sendBlock(u), level, sps, &
                                         ggiLevels(level)%sendInt1(:, u), &
                                         ggiLevels(level)%sendInt2(:, u), &
                                         ggiLevels(level)%sendHalo1(:, u), &
                                         useSecondOrder, doVisc, doSpatial, &
                                         sendBufb(off + 1:off + nPack))
            end do

        end do spectralLoop

        deallocate (sendBuf, recvBuf, recvBufb, sendBufb, reqs, statuses)
    end subroutine addConservativeGGIFluxes_b

#endif

end module ggiInterface_ad
