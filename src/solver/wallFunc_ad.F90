module wallFunc_ad
    !
    ! Exact discrete forward (tangent, _d) and reverse (adjoint, _b)
    ! differentiation of wall-function shear-stress correction (utauWF_dw),
    ! algebraic wall-function SA turbulence residual (zeroTurbWallFuncRes_block),
    ! and cubic-spline wall-function curve fits (curveUpRe, curveTupYp).
    !
    use constants
    implicit none

contains

#ifndef USE_COMPLEX

    subroutine curveUpRe_valAndDeriv(Re, upRe, dupRe_dRe)
        use paramTurb
        implicit none
        real(kind=realType), intent(in) :: Re
        real(kind=realType), intent(out) :: upRe, dupRe_dRe

        integer(kind=intType) :: ii, nn, start
        real(kind=realType) :: x, x2, x3

        if (Re <= reT(0)) then
            if (Re > zero) then
                x = sqrt(Re / reT(0))
                upRe = x * up0(1)
                dupRe_dRe = half * up0(1) / (x * reT(0))
            else
                upRe = zero
                dupRe_dRe = zero
            end if
        else if (Re >= reT(nFit)) then
            nn = nFit
            x = reT(nn) - reT(nn - 1)
            x2 = x * x
            x3 = x * x2
            upRe = up0(nn) + up1(nn) * x + up2(nn) * x2 + up3(nn) * x3
            dupRe_dRe = zero
        else
            ii = nFit
            start = 1
            do
                nn = start + ii / 2
                if (Re > reT(nn)) then
                    start = nn + 1
                    ii = ii - 1
                else if (Re >= reT(nn - 1)) then
                    exit
                end if
                ii = ii / 2
            end do
            x = Re - reT(nn - 1)
            x2 = x * x
            x3 = x * x2
            upRe = up0(nn) + up1(nn) * x + up2(nn) * x2 + up3(nn) * x3
            dupRe_dRe = up1(nn) + two * up2(nn) * x + three * up3(nn) * x2
        end if
    end subroutine curveUpRe_valAndDeriv

    subroutine curveTupYpSA_valAndDeriv(yp, tupVal, dtup_dyp)
        use paramTurb
        implicit none
        real(kind=realType), intent(in) :: yp
        real(kind=realType), intent(out) :: tupVal, dtup_dyp

        integer(kind=intType) :: ii, nn, start
        real(kind=realType) :: x, x2, x3, poly, dpoly

        if (yp <= ypT(0)) then
            x = yp / ypT(0)
            tupVal = x * tup0(1, itu1)
            dtup_dyp = tup0(1, itu1) / ypT(0)
        else if (yp >= ypT(nFit)) then
            nn = nFit
            x = ypT(nn) - ypT(nn - 1)
            x2 = x * x; x3 = x * x2
            poly = tup0(nn, itu1) + tup1(nn, itu1) * x + tup2(nn, itu1) * x2 + tup3(nn, itu1) * x3
            if (tuLogFit(itu1)) then
                tupVal = exp(poly)
            else
                tupVal = poly
            end if
            dtup_dyp = zero
        else
            ii = nFit
            start = 1
            do
                nn = start + ii / 2
                if (yp > ypT(nn)) then
                    start = nn + 1
                    ii = ii - 1
                else if (yp >= ypT(nn - 1)) then
                    exit
                end if
                ii = ii / 2
            end do
            x = yp - ypT(nn - 1)
            x2 = x * x; x3 = x * x2
            poly = tup0(nn, itu1) + tup1(nn, itu1) * x + tup2(nn, itu1) * x2 + tup3(nn, itu1) * x3
            dpoly = tup1(nn, itu1) + two * tup2(nn, itu1) * x + three * tup3(nn, itu1) * x2
            if (tuLogFit(itu1)) then
                tupVal = exp(poly)
                dtup_dyp = tupVal * dpoly
            else
                tupVal = poly
                dtup_dyp = dpoly
            end if
        end if
    end subroutine curveTupYpSA_valAndDeriv

    subroutine utauWF_dw_d(rFilv)
        use blockPointers, only: si, sj, sk, sid, sjd, skd, dw, dwd, rlv, rlvd, d2wall, d2walld, &
                                 w, wd, BCData, BCDatad, viscSubFace, viscSubFaced, &
                                 ie, je, ke, il, jl, kl, nViscBocos, BCFaceID, iblank
        use inputPhysics, only: wallFunctions
        implicit none

        real(kind=realType), intent(in) :: rFilv

        integer(kind=intType) :: i, j, nn
        real(kind=realType) :: fact, rblank
        real(kind=realType) :: tauxx0, tauyy0, tauzz0, tauxy0, tauxz0, tauyz0
        real(kind=realType) :: tauxx0d, tauyy0d, tauzz0d, tauxy0d, tauxz0d, tauyz0d
        real(kind=realType) :: tauxx, tauyy, tauzz, tauxy, tauxz, tauyz
        real(kind=realType) :: tauxxd, tauyyd, tauzzd, tauxyd, tauxzd, tauyzd
        real(kind=realType) :: rbar, rbard, ubar, ubard, vbar, vbard, wbar, wbard
        real(kind=realType) :: vvx, vvxd, vvy, vvyd, vvz, vvzd
        real(kind=realType) :: veln, velnd, veltx, veltxd, velty, veltyd, veltz, veltzd
        real(kind=realType) :: v2t, veltmag, veltmagd, tx, txd, ty, tyd, tz, tzd
        real(kind=realType) :: nx, nxd, ny, nyd, nz, nzd
        real(kind=realType) :: txnx, txnxd, txny, txnyd, txnz, txnzd
        real(kind=realType) :: tynx, tynxd, tyny, tynyd, tynz, tynzd
        real(kind=realType) :: tznx, tznxd, tzny, tznyd, tznz, tznzd
        real(kind=realType) :: tautn0, tautn0d, re, red, upRe, dupRe, upSafe, upSafed
        real(kind=realType) :: utau, utaud, tauWall, tauWalld, tautn, tautnd
        real(kind=realType) :: fmx, fmxd, fmy, fmyd, fmz, fmzd, frhoE, frhoEd
        real(kind=realType) :: e1, e1d, e2, e2d, e3, e3d

        real(kind=realType), dimension(:, :, :), pointer :: ww1, ww2, ww1d, ww2d
        real(kind=realType), dimension(:, :, :), pointer :: ss, ssd, rres, rresd
        real(kind=realType), dimension(:, :, :), pointer :: norm, normd
        real(kind=realType), dimension(:, :), pointer :: rrlv2, rrlv2d, dd2Wall2, dd2Wall2d
        integer(kind=intType), dimension(:, :), pointer :: ib

        if (.not. wallFunctions) return

        viscSubfaces: do nn = 1, nViscBocos
            select case (BCFaceID(nn))
            case (iMin)
                fact = -one
                ss => si(1, :, :, :); ssd => sid(1, :, :, :)
                rres => dw(2, 1:, 1:, :); rresd => dwd(2, 1:, 1:, :)
                ww2 => w(2, 1:, 1:, :); ww2d => wd(2, 1:, 1:, :)
                ww1 => w(1, 1:, 1:, :); ww1d => wd(1, 1:, 1:, :)
                dd2Wall2 => d2Wall(2, :, :); dd2Wall2d => d2Walld(2, :, :)
                rrlv2 => rlv(2, 1:, 1:); rrlv2d => rlvd(2, 1:, 1:)
                ib => iblank(2, 1:, 1:)
            case (iMax)
                fact = one
                ss => si(il, :, :, :); ssd => sid(il, :, :, :)
                rres => dw(il, 1:, 1:, :); rresd => dwd(il, 1:, 1:, :)
                ww2 => w(il, 1:, 1:, :); ww2d => wd(il, 1:, 1:, :)
                ww1 => w(ie, 1:, 1:, :); ww1d => wd(ie, 1:, 1:, :)
                dd2Wall2 => d2Wall(il, :, :); dd2Wall2d => d2Walld(il, :, :)
                rrlv2 => rlv(il, 1:, 1:); rrlv2d => rlvd(il, 1:, 1:)
                ib => iblank(il, 1:, 1:)
            case (jMin)
                fact = -one
                ss => sj(:, 1, :, :); ssd => sjd(:, 1, :, :)
                rres => dw(1:, 2, 1:, :); rresd => dwd(1:, 2, 1:, :)
                ww2 => w(1:, 2, 1:, :); ww2d => wd(1:, 2, 1:, :)
                ww1 => w(1:, 1, 1:, :); ww1d => wd(1:, 1, 1:, :)
                dd2Wall2 => d2Wall(:, 2, :); dd2Wall2d => d2Walld(:, 2, :)
                rrlv2 => rlv(1:, 2, 1:); rrlv2d => rlvd(1:, 2, 1:)
                ib => iblank(1:, 2, 1:)
            case (jMax)
                fact = one
                ss => sj(:, jl, :, :); ssd => sjd(:, jl, :, :)
                rres => dw(1:, jl, 1:, :); rresd => dwd(1:, jl, 1:, :)
                ww2 => w(1:, jl, 1:, :); ww2d => wd(1:, jl, 1:, :)
                ww1 => w(1:, je, 1:, :); ww1d => wd(1:, je, 1:, :)
                dd2Wall2 => d2Wall(:, jl, :); dd2Wall2d => d2Walld(:, jl, :)
                rrlv2 => rlv(1:, jl, 1:); rrlv2d => rlvd(1:, jl, 1:)
                ib => iblank(1:, jl, 1:)
            case (kMin)
                fact = -one
                ss => sk(:, :, 1, :); ssd => skd(:, :, 1, :)
                rres => dw(1:, 1:, 2, :); rresd => dwd(1:, 1:, 2, :)
                ww2 => w(1:, 1:, 2, :); ww2d => wd(1:, 1:, 2, :)
                ww1 => w(1:, 1:, 1, :); ww1d => wd(1:, 1:, 1, :)
                dd2Wall2 => d2Wall(:, :, 2); dd2Wall2d => d2Walld(:, :, 2)
                rrlv2 => rlv(1:, 1:, 2); rrlv2d => rlvd(1:, 1:, 2)
                ib => iblank(1:, 1:, 2)
            case (kMax)
                fact = one
                ss => sk(:, :, kl, :); ssd => skd(:, :, kl, :)
                rres => dw(1:, 1:, kl, :); rresd => dwd(1:, 1:, kl, :)
                ww2 => w(1:, 1:, kl, :); ww2d => wd(1:, 1:, kl, :)
                ww1 => w(1:, 1:, ke, :); ww1d => wd(1:, 1:, ke, :)
                dd2Wall2 => d2Wall(:, :, kl); dd2Wall2d => d2Walld(:, :, kl)
                rrlv2 => rlv(1:, 1:, kl); rrlv2d => rlvd(1:, 1:, kl)
                ib => iblank(1:, 1:, kl)
            end select

            norm => BCData(nn)%norm
            normd => BCDatad(nn)%norm

            do j = (BCData(nn)%jnBeg + 1), BCData(nn)%jnEnd
                do i = (BCData(nn)%inBeg + 1), BCData(nn)%inEnd
                    tauxx0 = viscSubface(nn)%tau(i, j, 1); tauxx0d = viscSubfaced(nn)%tau(i, j, 1)
                    tauyy0 = viscSubface(nn)%tau(i, j, 2); tauyy0d = viscSubfaced(nn)%tau(i, j, 2)
                    tauzz0 = viscSubface(nn)%tau(i, j, 3); tauzz0d = viscSubfaced(nn)%tau(i, j, 3)
                    tauxy0 = viscSubface(nn)%tau(i, j, 4); tauxy0d = viscSubfaced(nn)%tau(i, j, 4)
                    tauxz0 = viscSubface(nn)%tau(i, j, 5); tauxz0d = viscSubfaced(nn)%tau(i, j, 5)
                    tauyz0 = viscSubface(nn)%tau(i, j, 6); tauyz0d = viscSubfaced(nn)%tau(i, j, 6)

                    rbar = half * (ww2(i, j, irho) + ww1(i, j, irho))
                    rbard = half * (ww2d(i, j, irho) + ww1d(i, j, irho))
                    ubar = half * (ww2(i, j, ivx) + ww1(i, j, ivx))
                    ubard = half * (ww2d(i, j, ivx) + ww1d(i, j, ivx))
                    vbar = half * (ww2(i, j, ivy) + ww1(i, j, ivy))
                    vbard = half * (ww2d(i, j, ivy) + ww1d(i, j, ivy))
                    wbar = half * (ww2(i, j, ivz) + ww1(i, j, ivz))
                    wbard = half * (ww2d(i, j, ivz) + ww1d(i, j, ivz))

                    vvx = ww2(i, j, ivx) - ubar; vvxd = ww2d(i, j, ivx) - ubard
                    vvy = ww2(i, j, ivy) - vbar; vvyd = ww2d(i, j, ivy) - vbard
                    vvz = ww2(i, j, ivz) - wbar; vvzd = ww2d(i, j, ivz) - wbard

                    nx = norm(i, j, 1); nxd = normd(i, j, 1)
                    ny = norm(i, j, 2); nyd = normd(i, j, 2)
                    nz = norm(i, j, 3); nzd = normd(i, j, 3)

                    veln = vvx * nx + vvy * ny + vvz * nz
                    velnd = vvxd * nx + vvx * nxd + vvyd * ny + vvy * nyd + vvzd * nz + vvz * nzd

                    veltx = vvx - veln * nx; veltxd = vvxd - velnd * nx - veln * nxd
                    velty = vvy - veln * ny; veltyd = vvyd - velnd * ny - veln * nyd
                    veltz = vvz - veln * nz; veltzd = vvzd - velnd * nz - veln * nzd

                    v2t = veltx * veltx + velty * velty + veltz * veltz
                    if (sqrt(v2t) > eps) then
                        veltmag = sqrt(v2t)
                        veltmagd = (veltx * veltxd + velty * veltyd + veltz * veltzd) / veltmag
                    else
                        veltmag = eps
                        veltmagd = zero
                    end if

                    tx = veltx / veltmag; txd = (veltxd - tx * veltmagd) / veltmag
                    ty = velty / veltmag; tyd = (veltyd - ty * veltmagd) / veltmag
                    tz = veltz / veltmag; tzd = (veltzd - tz * veltmagd) / veltmag

                    txnx = -tx * nx; txnxd = -(txd * nx + tx * nxd)
                    txny = -tx * ny; txnyd = -(txd * ny + tx * nyd)
                    txnz = -tx * nz; txnzd = -(txd * nz + tx * nzd)
                    tynx = -ty * nx; tynxd = -(tyd * nx + ty * nxd)
                    tyny = -ty * ny; tynyd = -(tyd * ny + ty * nyd)
                    tynz = -ty * nz; tynzd = -(tyd * nz + ty * nzd)
                    tznx = -tz * nx; tznxd = -(tzd * nx + tz * nxd)
                    tzny = -tz * ny; tznyd = -(tzd * ny + tz * nyd)
                    tznz = -tz * nz; tznzd = -(tzd * nz + tz * nzd)

                    tautn0 = tauxx0 * txnx + tauyy0 * tyny + tauzz0 * tznz &
                           + tauxy0 * (txny + tynx) + tauxz0 * (txnz + tznx) + tauyz0 * (tynz + tzny)
                    tautn0d = tauxx0d * txnx + tauxx0 * txnxd + tauyy0d * tyny + tauyy0 * tynyd &
                            + tauzz0d * tznz + tauzz0 * tznzd &
                            + tauxy0d * (txny + tynx) + tauxy0 * (txnyd + tynxd) &
                            + tauxz0d * (txnz + tznx) + tauxz0 * (txnzd + tznxd) &
                            + tauyz0d * (tynz + tzny) + tauyz0 * (tynzd + tznyd)

                    re = ww2(i, j, irho) * veltmag * dd2Wall2(i - 1, j - 1) / rrlv2(i, j)
                    red = (ww2d(i, j, irho) * veltmag * dd2Wall2(i - 1, j - 1) &
                         + ww2(i, j, irho) * veltmagd * dd2Wall2(i - 1, j - 1) &
                         + ww2(i, j, irho) * veltmag * dd2Wall2d(i - 1, j - 1) &
                         - re * rrlv2d(i, j)) / rrlv2(i, j)

                    call curveUpRe_valAndDeriv(re, upRe, dupRe)
                    if (upRe > eps) then
                        upSafe = upRe; upSafed = dupRe * red
                    else
                        upSafe = eps; upSafed = zero
                    end if

                    utau = veltmag / upSafe
                    utaud = (veltmagd - utau * upSafed) / upSafe
                    tauWall = rbar * utau * utau
                    tauWalld = rbard * utau * utau + two * rbar * utau * utaud

                    tautn = rFilv * tauWall - tautn0
                    tautnd = rFilv * tauWalld - tautn0d

                    tauxx = two * tautn * txnx; tauxxd = two * (tautnd * txnx + tautn * txnxd)
                    tauyy = two * tautn * tyny; tauyyd = two * (tautnd * tyny + tautn * tynyd)
                    tauzz = two * tautn * tznz; tauzzd = two * (tautnd * tznz + tautn * tznzd)
                    tauxy = tautn * (txny + tynx); tauxyd = tautnd * (txny + tynx) + tautn * (txnyd + tynxd)
                    tauxz = tautn * (txnz + tznx); tauxzd = tautnd * (txnz + tznx) + tautn * (txnzd + tznxd)
                    tauyz = tautn * (tynz + tzny); tauyzd = tautnd * (tynz + tzny) + tautn * (tynzd + tznyd)

                    fmx = tauxx * ss(i, j, 1) + tauxy * ss(i, j, 2) + tauxz * ss(i, j, 3)
                    fmxd = tauxxd * ss(i, j, 1) + tauxx * ssd(i, j, 1) &
                         + tauxyd * ss(i, j, 2) + tauxy * ssd(i, j, 2) &
                         + tauxzd * ss(i, j, 3) + tauxz * ssd(i, j, 3)
                    fmy = tauxy * ss(i, j, 1) + tauyy * ss(i, j, 2) + tauyz * ss(i, j, 3)
                    fmyd = tauxyd * ss(i, j, 1) + tauxy * ssd(i, j, 1) &
                         + tauyyd * ss(i, j, 2) + tauyy * ssd(i, j, 2) &
                         + tauyzd * ss(i, j, 3) + tauyz * ssd(i, j, 3)
                    fmz = tauxz * ss(i, j, 1) + tauyz * ss(i, j, 2) + tauzz * ss(i, j, 3)
                    fmzd = tauxzd * ss(i, j, 1) + tauxz * ssd(i, j, 1) &
                         + tauyzd * ss(i, j, 2) + tauyz * ssd(i, j, 2) &
                         + tauzzd * ss(i, j, 3) + tauzz * ssd(i, j, 3)

                    e1 = ubar * tauxx + vbar * tauxy + wbar * tauxz
                    e2 = ubar * tauxy + vbar * tauyy + wbar * tauyz
                    e3 = ubar * tauxz + vbar * tauyz + wbar * tauzz
                    e1d = ubard * tauxx + ubar * tauxxd + vbard * tauxy + vbar * tauxyd + wbard * tauxz + wbar * tauxzd
                    e2d = ubard * tauxy + ubar * tauxyd + vbard * tauyy + vbar * tauyyd + wbard * tauyz + wbar * tauyzd
                    e3d = ubard * tauxz + ubar * tauxzd + vbard * tauyz + vbar * tauyzd + wbard * tauzz + wbar * tauzzd
                    frhoE = e1 * ss(i, j, 1) + e2 * ss(i, j, 2) + e3 * ss(i, j, 3)
                    frhoEd = e1d * ss(i, j, 1) + e1 * ssd(i, j, 1) &
                           + e2d * ss(i, j, 2) + e2 * ssd(i, j, 2) &
                           + e3d * ss(i, j, 3) + e3 * ssd(i, j, 3)

                    rblank = max(real(ib(i, j), realType), zero)

                    rres(i, j, imx) = rres(i, j, imx) - fact * fmx * rblank
                    rres(i, j, imy) = rres(i, j, imy) - fact * fmy * rblank
                    rres(i, j, imz) = rres(i, j, imz) - fact * fmz * rblank
                    rres(i, j, irhoE) = rres(i, j, irhoE) - fact * frhoE * rblank

                    rresd(i, j, imx) = rresd(i, j, imx) - fact * fmxd * rblank
                    rresd(i, j, imy) = rresd(i, j, imy) - fact * fmyd * rblank
                    rresd(i, j, imz) = rresd(i, j, imz) - fact * fmzd * rblank
                    rresd(i, j, irhoE) = rresd(i, j, irhoE) - fact * frhoEd * rblank

                    viscSubface(nn)%utau(i, j) = utau
                    viscSubfaced(nn)%utau(i, j) = utaud

                    viscSubface(nn)%tau(i, j, 1) = tauxx0 + tauxx
                    viscSubface(nn)%tau(i, j, 2) = tauyy0 + tauyy
                    viscSubface(nn)%tau(i, j, 3) = tauzz0 + tauzz
                    viscSubface(nn)%tau(i, j, 4) = tauxy0 + tauxy
                    viscSubface(nn)%tau(i, j, 5) = tauxz0 + tauxz
                    viscSubface(nn)%tau(i, j, 6) = tauyz0 + tauyz

                    viscSubfaced(nn)%tau(i, j, 1) = tauxx0d + tauxxd
                    viscSubfaced(nn)%tau(i, j, 2) = tauyy0d + tauyyd
                    viscSubfaced(nn)%tau(i, j, 3) = tauzz0d + tauzzd
                    viscSubfaced(nn)%tau(i, j, 4) = tauxy0d + tauxyd
                    viscSubfaced(nn)%tau(i, j, 5) = tauxz0d + tauxzd
                    viscSubfaced(nn)%tau(i, j, 6) = tauyz0d + tauyzd
                end do
            end do
        end do viscSubfaces
    end subroutine utauWF_dw_d

    subroutine utauWF_dw_b(rFilv, useSpatial)
        !
        ! Reverse-mode differentiation of utauWF_dw.
        ! Expects viscSubface(nn)%tau to hold pre-WF viscousFlux tau!
        !
        use blockPointers, only: si, sj, sk, sid, sjd, skd, dw, dwd, rlv, rlvd, d2wall, d2walld, &
                                 w, wd, BCData, BCDatad, viscSubFace, viscSubFaced, &
                                 ie, je, ke, il, jl, kl, nViscBocos, BCFaceID, iblank
        use inputPhysics, only: wallFunctions
        implicit none

        real(kind=realType), intent(in) :: rFilv
        logical, intent(in) :: useSpatial

        integer(kind=intType) :: i, j, nn
        real(kind=realType) :: fact, rblank
        real(kind=realType) :: tauxx0, tauyy0, tauzz0, tauxy0, tauxz0, tauyz0
        real(kind=realType) :: tauxx, tauyy, tauzz, tauxy, tauxz, tauyz
        real(kind=realType) :: rbar, ubar, vbar, wbar, vvx, vvy, vvz
        real(kind=realType) :: nx, ny, nz, veln, veltx, velty, veltz, v2t, veltmag, tx, ty, tz
        real(kind=realType) :: txnx, txny, txnz, tynx, tyny, tynz, tznx, tzny, tznz
        real(kind=realType) :: tautn0, re, upRe, dupRe, upSafe, utau, tauWall, tautn
        real(kind=realType) :: e1, e2, e3
        ! Adjoints
        real(kind=realType) :: fmxb, fmyb, fmzb, frhoEb, e1b, e2b, e3b
        real(kind=realType) :: tauxxb, tauyyb, tauzzb, tauxyb, tauxzb, tauyzb
        real(kind=realType) :: tautnb, tautn0b, tauWallb, utaub, upSafeb, reb
        real(kind=realType) :: rbarb, ubarb, vbarb, wbarb, vvxb, vvyb, vvzb
        real(kind=realType) :: nxb, nyb, nzb, velnb, veltxb, veltyb, veltzb, veltmagb, txb, tyb, tzb
        real(kind=realType) :: txnxb, txnyb, txnzb, tynxb, tynyb, tynzb, tznxb, tznyb, tznzb

        real(kind=realType), dimension(:, :, :), pointer :: ww1, ww2, ww1d, ww2d
        real(kind=realType), dimension(:, :, :), pointer :: ss, ssd, rresd
        real(kind=realType), dimension(:, :, :), pointer :: norm, normd
        real(kind=realType), dimension(:, :), pointer :: rrlv2, rrlv2d, dd2Wall2, dd2Wall2d
        integer(kind=intType), dimension(:, :), pointer :: ib

        if (.not. wallFunctions) return

        viscSubfaces: do nn = nViscBocos, 1, -1
            select case (BCFaceID(nn))
            case (iMin)
                fact = -one
                ss => si(1, :, :, :); ssd => sid(1, :, :, :)
                rresd => dwd(2, 1:, 1:, :)
                ww2 => w(2, 1:, 1:, :); ww2d => wd(2, 1:, 1:, :)
                ww1 => w(1, 1:, 1:, :); ww1d => wd(1, 1:, 1:, :)
                dd2Wall2 => d2Wall(2, :, :); dd2Wall2d => d2Walld(2, :, :)
                rrlv2 => rlv(2, 1:, 1:); rrlv2d => rlvd(2, 1:, 1:)
                ib => iblank(2, 1:, 1:)
            case (iMax)
                fact = one
                ss => si(il, :, :, :); ssd => sid(il, :, :, :)
                rresd => dwd(il, 1:, 1:, :)
                ww2 => w(il, 1:, 1:, :); ww2d => wd(il, 1:, 1:, :)
                ww1 => w(ie, 1:, 1:, :); ww1d => wd(ie, 1:, 1:, :)
                dd2Wall2 => d2Wall(il, :, :); dd2Wall2d => d2Walld(il, :, :)
                rrlv2 => rlv(il, 1:, 1:); rrlv2d => rlvd(il, 1:, 1:)
                ib => iblank(il, 1:, 1:)
            case (jMin)
                fact = -one
                ss => sj(:, 1, :, :); ssd => sjd(:, 1, :, :)
                rresd => dwd(1:, 2, 1:, :)
                ww2 => w(1:, 2, 1:, :); ww2d => wd(1:, 2, 1:, :)
                ww1 => w(1:, 1, 1:, :); ww1d => wd(1:, 1, 1:, :)
                dd2Wall2 => d2Wall(:, 2, :); dd2Wall2d => d2Walld(:, 2, :)
                rrlv2 => rlv(1:, 2, 1:); rrlv2d => rlvd(1:, 2, 1:)
                ib => iblank(1:, 2, 1:)
            case (jMax)
                fact = one
                ss => sj(:, jl, :, :); ssd => sjd(:, jl, :, :)
                rresd => dwd(1:, jl, 1:, :)
                ww2 => w(1:, jl, 1:, :); ww2d => wd(1:, jl, 1:, :)
                ww1 => w(1:, je, 1:, :); ww1d => wd(1:, je, 1:, :)
                dd2Wall2 => d2Wall(:, jl, :); dd2Wall2d => d2Walld(:, jl, :)
                rrlv2 => rlv(1:, jl, 1:); rrlv2d => rlvd(1:, jl, 1:)
                ib => iblank(1:, jl, 1:)
            case (kMin)
                fact = -one
                ss => sk(:, :, 1, :); ssd => skd(:, :, 1, :)
                rresd => dwd(1:, 1:, 2, :)
                ww2 => w(1:, 1:, 2, :); ww2d => wd(1:, 1:, 2, :)
                ww1 => w(1:, 1:, 1, :); ww1d => wd(1:, 1:, 1, :)
                dd2Wall2 => d2Wall(:, :, 2); dd2Wall2d => d2Walld(:, :, 2)
                rrlv2 => rlv(1:, 1:, 2); rrlv2d => rlvd(1:, 1:, 2)
                ib => iblank(1:, 1:, 2)
            case (kMax)
                fact = one
                ss => sk(:, :, kl, :); ssd => skd(:, :, kl, :)
                rresd => dwd(1:, 1:, kl, :)
                ww2 => w(1:, 1:, kl, :); ww2d => wd(1:, 1:, kl, :)
                ww1 => w(1:, 1:, ke, :); ww1d => wd(1:, 1:, ke, :)
                dd2Wall2 => d2Wall(:, :, kl); dd2Wall2d => d2Walld(:, :, kl)
                rrlv2 => rlv(1:, 1:, kl); rrlv2d => rlvd(1:, 1:, kl)
                ib => iblank(1:, 1:, kl)
            end select

            norm => BCData(nn)%norm
            normd => BCDatad(nn)%norm

            do j = BCData(nn)%jnEnd, (BCData(nn)%jnBeg + 1), -1
                do i = BCData(nn)%inEnd, (BCData(nn)%inBeg + 1), -1
                    ! Forward recompute using pre-WF tau
                    tauxx0 = viscSubface(nn)%tau(i, j, 1)
                    tauyy0 = viscSubface(nn)%tau(i, j, 2)
                    tauzz0 = viscSubface(nn)%tau(i, j, 3)
                    tauxy0 = viscSubface(nn)%tau(i, j, 4)
                    tauxz0 = viscSubface(nn)%tau(i, j, 5)
                    tauyz0 = viscSubface(nn)%tau(i, j, 6)

                    rbar = half * (ww2(i, j, irho) + ww1(i, j, irho))
                    ubar = half * (ww2(i, j, ivx) + ww1(i, j, ivx))
                    vbar = half * (ww2(i, j, ivy) + ww1(i, j, ivy))
                    wbar = half * (ww2(i, j, ivz) + ww1(i, j, ivz))
                    vvx = ww2(i, j, ivx) - ubar
                    vvy = ww2(i, j, ivy) - vbar
                    vvz = ww2(i, j, ivz) - wbar
                    nx = norm(i, j, 1); ny = norm(i, j, 2); nz = norm(i, j, 3)
                    veln = vvx * nx + vvy * ny + vvz * nz
                    veltx = vvx - veln * nx; velty = vvy - veln * ny; veltz = vvz - veln * nz
                    v2t = veltx * veltx + velty * velty + veltz * veltz
                    veltmag = max(eps, sqrt(v2t))
                    tx = veltx / veltmag; ty = velty / veltmag; tz = veltz / veltmag

                    txnx = -tx * nx; txny = -tx * ny; txnz = -tx * nz
                    tynx = -ty * nx; tyny = -ty * ny; tynz = -ty * nz
                    tznx = -tz * nx; tzny = -tz * ny; tznz = -tz * nz

                    tautn0 = tauxx0 * txnx + tauyy0 * tyny + tauzz0 * tznz &
                           + tauxy0 * (txny + tynx) + tauxz0 * (txnz + tznx) + tauyz0 * (tynz + tzny)
                    re = ww2(i, j, irho) * veltmag * dd2Wall2(i - 1, j - 1) / rrlv2(i, j)
                    call curveUpRe_valAndDeriv(re, upRe, dupRe)
                    upSafe = max(upRe, eps)
                    utau = veltmag / upSafe
                    tauWall = rbar * utau * utau
                    tautn = rFilv * tauWall - tautn0

                    tauxx = two * tautn * txnx; tauyy = two * tautn * tyny; tauzz = two * tautn * tznz
                    tauxy = tautn * (txny + tynx); tauxz = tautn * (txnz + tznx); tauyz = tautn * (tynz + tzny)
                    e1 = ubar * tauxx + vbar * tauxy + wbar * tauxz
                    e2 = ubar * tauxy + vbar * tauyy + wbar * tauyz
                    e3 = ubar * tauxz + vbar * tauyz + wbar * tauzz
                    rblank = max(real(ib(i, j), realType), zero)

                    ! Reverse accumulation from viscSubfaced%tau, viscSubfaced%utau, and rresd
                    tauxxb = viscSubfaced(nn)%tau(i, j, 1)
                    tauyyb = viscSubfaced(nn)%tau(i, j, 2)
                    tauzzb = viscSubfaced(nn)%tau(i, j, 3)
                    tauxyb = viscSubfaced(nn)%tau(i, j, 4)
                    tauxzb = viscSubfaced(nn)%tau(i, j, 5)
                    tauyzb = viscSubfaced(nn)%tau(i, j, 6)

                    utaub = viscSubfaced(nn)%utau(i, j)
                    viscSubfaced(nn)%utau(i, j) = zero

                    fmxb = -fact * rblank * rresd(i, j, imx)
                    fmyb = -fact * rblank * rresd(i, j, imy)
                    fmzb = -fact * rblank * rresd(i, j, imz)
                    frhoEb = -fact * rblank * rresd(i, j, irhoE)

                    e1b = ss(i, j, 1) * frhoEb; e2b = ss(i, j, 2) * frhoEb; e3b = ss(i, j, 3) * frhoEb
                    if (useSpatial) then
                        ssd(i, j, 1) = ssd(i, j, 1) + tauxx * fmxb + tauxy * fmyb + tauxz * fmzb + e1 * frhoEb
                        ssd(i, j, 2) = ssd(i, j, 2) + tauxy * fmxb + tauyy * fmyb + tauyz * fmzb + e2 * frhoEb
                        ssd(i, j, 3) = ssd(i, j, 3) + tauxz * fmxb + tauyz * fmyb + tauzz * fmzb + e3 * frhoEb
                    end if

                    tauxxb = tauxxb + ss(i, j, 1) * fmxb + ubar * e1b
                    tauyyb = tauyyb + ss(i, j, 2) * fmyb + vbar * e2b
                    tauzzb = tauzzb + ss(i, j, 3) * fmzb + wbar * e3b
                    tauxyb = tauxyb + ss(i, j, 2) * fmxb + ss(i, j, 1) * fmyb + vbar * e1b + ubar * e2b
                    tauxzb = tauxzb + ss(i, j, 3) * fmxb + ss(i, j, 1) * fmzb + wbar * e1b + ubar * e3b
                    tauyzb = tauyzb + ss(i, j, 3) * fmyb + ss(i, j, 2) * fmzb + wbar * e2b + vbar * e3b

                    ubarb = tauxx * e1b + tauxy * e2b + tauxz * e3b
                    vbarb = tauxy * e1b + tauyy * e2b + tauyz * e3b
                    wbarb = tauxz * e1b + tauyz * e2b + tauzz * e3b

                    tautnb = two * txnx * tauxxb + two * tyny * tauyyb + two * tznz * tauzzb &
                           + (txny + tynx) * tauxyb + (txnz + tznx) * tauxzb + (tynz + tzny) * tauyzb
                    txnxb = two * tautn * tauxxb
                    tynyb = two * tautn * tauyyb
                    tznzb = two * tautn * tauzzb
                    txnyb = tautn * tauxyb; tynxb = tautn * tauxyb
                    txnzb = tautn * tauxzb; tznxb = tautn * tauxzb
                    tynzb = tautn * tauyzb; tznyb = tautn * tauyzb

                    tauWallb = rFilv * tautnb
                    tautn0b = -tautnb

                    rbarb = utau * utau * tauWallb
                    utaub = utaub + two * rbar * utau * tauWallb
                    veltmagb = utaub / upSafe
                    upSafeb = -(utau / upSafe) * utaub
                    if (upRe > eps) then
                        reb = dupRe * upSafeb
                    else
                        reb = zero
                    end if

                    ww2d(i, j, irho) = ww2d(i, j, irho) + (veltmag * dd2Wall2(i - 1, j - 1) / rrlv2(i, j)) * reb
                    veltmagb = veltmagb + (ww2(i, j, irho) * dd2Wall2(i - 1, j - 1) / rrlv2(i, j)) * reb
                    if (useSpatial) then
                        dd2Wall2d(i - 1, j - 1) = dd2Wall2d(i - 1, j - 1) + (ww2(i, j, irho) * veltmag / rrlv2(i, j)) * reb
                    end if
                    rrlv2d(i, j) = rrlv2d(i, j) - (re / rrlv2(i, j)) * reb

                    ! Reverse tautn0 -> pre-WF viscSubfaced%tau (note: tau0 already holds tau_post_b from above!)
                    viscSubfaced(nn)%tau(i, j, 1) = viscSubfaced(nn)%tau(i, j, 1) + txnx * tautn0b
                    viscSubfaced(nn)%tau(i, j, 2) = viscSubfaced(nn)%tau(i, j, 2) + tyny * tautn0b
                    viscSubfaced(nn)%tau(i, j, 3) = viscSubfaced(nn)%tau(i, j, 3) + tznz * tautn0b
                    viscSubfaced(nn)%tau(i, j, 4) = viscSubfaced(nn)%tau(i, j, 4) + (txny + tynx) * tautn0b
                    viscSubfaced(nn)%tau(i, j, 5) = viscSubfaced(nn)%tau(i, j, 5) + (txnz + tznx) * tautn0b
                    viscSubfaced(nn)%tau(i, j, 6) = viscSubfaced(nn)%tau(i, j, 6) + (tynz + tzny) * tautn0b

                    txnxb = txnxb + tauxx0 * tautn0b
                    tynyb = tynyb + tauyy0 * tautn0b
                    tznzb = tznzb + tauzz0 * tautn0b
                    txnyb = txnyb + tauxy0 * tautn0b; tynxb = tynxb + tauxy0 * tautn0b
                    txnzb = txnzb + tauxz0 * tautn0b; tznxb = tznxb + tauxz0 * tautn0b
                    tynzb = tynzb + tauyz0 * tautn0b; tznyb = tznyb + tauyz0 * tautn0b

                    txb = -(nx * txnxb + ny * txnyb + nz * txnzb)
                    tyb = -(nx * tynxb + ny * tynyb + nz * tynzb)
                    tzb = -(nx * tznxb + ny * tznyb + nz * tznzb)
                    nxb = -(tx * txnxb + ty * tynxb + tz * tznxb)
                    nyb = -(tx * txnyb + ty * tynyb + tz * tznyb)
                    nzb = -(tx * txnzb + ty * tynzb + tz * tznzb)

                    veltxb = txb / veltmag
                    veltyb = tyb / veltmag
                    veltzb = tzb / veltmag
                    veltmagb = veltmagb - (tx * txb + ty * tyb + tz * tzb) / veltmag
                    if (sqrt(v2t) > eps) then
                        veltxb = veltxb + tx * veltmagb
                        veltyb = veltyb + ty * veltmagb
                        veltzb = veltzb + tz * veltmagb
                    end if

                    velnb = -(nx * veltxb + ny * veltyb + nz * veltzb)
                    nxb = nxb - veln * veltxb + vvx * velnb
                    nyb = nyb - veln * veltyb + vvy * velnb
                    nzb = nzb - veln * veltzb + vvz * velnb
                    if (useSpatial) then
                        normd(i, j, 1) = normd(i, j, 1) + nxb
                        normd(i, j, 2) = normd(i, j, 2) + nyb
                        normd(i, j, 3) = normd(i, j, 3) + nzb
                    end if

                    vvxb = veltxb + nx * velnb
                    vvyb = veltyb + ny * velnb
                    vvzb = veltzb + nz * velnb

                    ww2d(i, j, ivx) = ww2d(i, j, ivx) + vvxb
                    ww2d(i, j, ivy) = ww2d(i, j, ivy) + vvyb
                    ww2d(i, j, ivz) = ww2d(i, j, ivz) + vvzb
                    ubarb = ubarb - vvxb; vbarb = vbarb - vvyb; wbarb = wbarb - vvzb

                    ww2d(i, j, irho) = ww2d(i, j, irho) + half * rbarb
                    ww1d(i, j, irho) = ww1d(i, j, irho) + half * rbarb
                    ww2d(i, j, ivx) = ww2d(i, j, ivx) + half * ubarb
                    ww1d(i, j, ivx) = ww1d(i, j, ivx) + half * ubarb
                    ww2d(i, j, ivy) = ww2d(i, j, ivy) + half * vbarb
                    ww1d(i, j, ivy) = ww1d(i, j, ivy) + half * vbarb
                    ww2d(i, j, ivz) = ww2d(i, j, ivz) + half * wbarb
                    ww1d(i, j, ivz) = ww1d(i, j, ivz) + half * wbarb
                end do
            end do
        end do viscSubfaces
    end subroutine utauWF_dw_b

    subroutine zeroTurbWallFuncRes_block_d()
        use blockPointers, only: dw, dwd, w, wd, rlv, rlvd, d2Wall, d2Walld, volRef, iblank, &
                                 BCData, viscSubface, viscSubfaced, il, jl, kl, nViscBocos, BCFaceID
        use inputIteration, only: turbResScale
        use inputPhysics, only: wallFunctions, turbModel
        implicit none

        integer(kind=intType) :: i, j, nn
        real(kind=realType) :: yp, ypd, tu1p, dtu1p, tu1pd, nuTarget, nuTargetd, rblank, scaleFac
        real(kind=realType), dimension(:, :, :), pointer :: ddw, ddwd, ww, wwd
        real(kind=realType), dimension(:, :), pointer :: rrlv, rrlvd, dd2Wall, dd2Walld, vvRef
        integer(kind=intType), dimension(:, :), pointer :: ib

        if (.not. wallFunctions) return
        if (turbModel /= spalartAllmaras .and. turbModel /= spalartAllmarasEdwards) return

        scaleFac = one / max(turbResScale(1), 1.0e-30_realType)

        do nn = 1, nViscBocos
            select case (BCFaceID(nn))
            case (iMin)
                ddw => dw(2, 1:, 1:, :); ddwd => dwd(2, 1:, 1:, :)
                ww => w(2, 1:, 1:, :); wwd => wd(2, 1:, 1:, :)
                rrlv => rlv(2, 1:, 1:); rrlvd => rlvd(2, 1:, 1:)
                dd2Wall => d2Wall(2, :, :); dd2Walld => d2Walld(2, :, :)
                vvRef => volRef(2, 1:, 1:); ib => iblank(2, 1:, 1:)
            case (iMax)
                ddw => dw(il, 1:, 1:, :); ddwd => dwd(il, 1:, 1:, :)
                ww => w(il, 1:, 1:, :); wwd => wd(il, 1:, 1:, :)
                rrlv => rlv(il, 1:, 1:); rrlvd => rlvd(il, 1:, 1:)
                dd2Wall => d2Wall(il, :, :); dd2Walld => d2Walld(il, :, :)
                vvRef => volRef(il, 1:, 1:); ib => iblank(il, 1:, 1:)
            case (jMin)
                ddw => dw(1:, 2, 1:, :); ddwd => dwd(1:, 2, 1:, :)
                ww => w(1:, 2, 1:, :); wwd => wd(1:, 2, 1:, :)
                rrlv => rlv(1:, 2, 1:); rrlvd => rlvd(1:, 2, 1:)
                dd2Wall => d2Wall(:, 2, :); dd2Walld => d2Walld(:, 2, :)
                vvRef => volRef(1:, 2, 1:); ib => iblank(1:, 2, 1:)
            case (jMax)
                ddw => dw(1:, jl, 1:, :); ddwd => dwd(1:, jl, 1:, :)
                ww => w(1:, jl, 1:, :); wwd => wd(1:, jl, 1:, :)
                rrlv => rlv(1:, jl, 1:); rrlvd => rlvd(1:, jl, 1:)
                dd2Wall => d2Wall(:, jl, :); dd2Walld => d2Walld(:, jl, :)
                vvRef => volRef(1:, jl, 1:); ib => iblank(1:, jl, 1:)
            case (kMin)
                ddw => dw(1:, 1:, 2, :); ddwd => dwd(1:, 1:, 2, :)
                ww => w(1:, 1:, 2, :); wwd => wd(1:, 1:, 2, :)
                rrlv => rlv(1:, 1:, 2); rrlvd => rlvd(1:, 1:, 2)
                dd2Wall => d2Wall(:, :, 2); dd2Walld => d2Walld(:, :, 2)
                vvRef => volRef(1:, 1:, 2); ib => iblank(1:, 1:, 2)
            case (kMax)
                ddw => dw(1:, 1:, kl, :); ddwd => dwd(1:, 1:, kl, :)
                ww => w(1:, 1:, kl, :); wwd => wd(1:, 1:, kl, :)
                rrlv => rlv(1:, 1:, kl); rrlvd => rlvd(1:, 1:, kl)
                dd2Wall => d2Wall(:, :, kl); dd2Walld => d2Walld(:, :, kl)
                vvRef => volRef(1:, 1:, kl); ib => iblank(1:, 1:, kl)
            end select

            do j = (BCData(nn)%jnBeg + 1), BCData(nn)%jnEnd
                do i = (BCData(nn)%inBeg + 1), BCData(nn)%inEnd
                    yp = ww(i, j, irho) * dd2Wall(i - 1, j - 1) * viscSubface(nn)%utau(i, j) / rrlv(i, j)
                    ypd = (wwd(i, j, irho) * dd2Wall(i - 1, j - 1) * viscSubface(nn)%utau(i, j) &
                         + ww(i, j, irho) * dd2Walld(i - 1, j - 1) * viscSubface(nn)%utau(i, j) &
                         + ww(i, j, irho) * dd2Wall(i - 1, j - 1) * viscSubfaced(nn)%utau(i, j) &
                         - yp * rrlvd(i, j)) / rrlv(i, j)
                    call curveTupYpSA_valAndDeriv(yp, tu1p, dtu1p)
                    tu1pd = dtu1p * ypd
                    nuTarget = tu1p * rrlv(i, j) / ww(i, j, irho)
                    nuTargetd = (tu1pd * rrlv(i, j) + tu1p * rrlvd(i, j) - nuTarget * wwd(i, j, irho)) / ww(i, j, irho)
                    rblank = max(real(ib(i, j), realType), zero)
                    ddw(i, j, itu1) = (ww(i, j, itu1) - nuTarget) * vvRef(i, j) * scaleFac * rblank
                    ddwd(i, j, itu1) = (wwd(i, j, itu1) - nuTargetd) * vvRef(i, j) * scaleFac * rblank
                end do
            end do
        end do
    end subroutine zeroTurbWallFuncRes_block_d

    subroutine zeroTurbWallFuncRes_block_b(useSpatial)
        use blockPointers, only: dwd, w, wd, rlv, rlvd, d2Wall, d2Walld, volRef, iblank, &
                                 BCData, viscSubface, viscSubfaced, il, jl, kl, nViscBocos, BCFaceID
        use inputIteration, only: turbResScale
        use inputPhysics, only: wallFunctions, turbModel
        implicit none

        logical, intent(in) :: useSpatial

        integer(kind=intType) :: i, j, nn
        real(kind=realType) :: yp, tu1p, dtu1p, nuTarget, rblank, scaleFac
        real(kind=realType) :: resb, nuTargetb, tu1pb, ypb
        real(kind=realType), dimension(:, :, :), pointer :: ddwd, ww, wwd
        real(kind=realType), dimension(:, :), pointer :: rrlv, rrlvd, dd2Wall, dd2Walld, vvRef
        integer(kind=intType), dimension(:, :), pointer :: ib

        if (.not. wallFunctions) return
        if (turbModel /= spalartAllmaras .and. turbModel /= spalartAllmarasEdwards) return

        scaleFac = one / max(turbResScale(1), 1.0e-30_realType)

        do nn = nViscBocos, 1, -1
            select case (BCFaceID(nn))
            case (iMin)
                ddwd => dwd(2, 1:, 1:, :); ww => w(2, 1:, 1:, :); wwd => wd(2, 1:, 1:, :)
                rrlv => rlv(2, 1:, 1:); rrlvd => rlvd(2, 1:, 1:)
                dd2Wall => d2Wall(2, :, :); dd2Walld => d2Walld(2, :, :)
                vvRef => volRef(2, 1:, 1:); ib => iblank(2, 1:, 1:)
            case (iMax)
                ddwd => dwd(il, 1:, 1:, :); ww => w(il, 1:, 1:, :); wwd => wd(il, 1:, 1:, :)
                rrlv => rlv(il, 1:, 1:); rrlvd => rlvd(il, 1:, 1:)
                dd2Wall => d2Wall(il, :, :); dd2Walld => d2Walld(il, :, :)
                vvRef => volRef(il, 1:, 1:); ib => iblank(il, 1:, 1:)
            case (jMin)
                ddwd => dwd(1:, 2, 1:, :); ww => w(1:, 2, 1:, :); wwd => wd(1:, 2, 1:, :)
                rrlv => rlv(1:, 2, 1:); rrlvd => rlvd(1:, 2, 1:)
                dd2Wall => d2Wall(:, 2, :); dd2Walld => d2Walld(:, 2, :)
                vvRef => volRef(1:, 2, 1:); ib => iblank(1:, 2, 1:)
            case (jMax)
                ddwd => dwd(1:, jl, 1:, :); ww => w(1:, jl, 1:, :); wwd => wd(1:, jl, 1:, :)
                rrlv => rlv(1:, jl, 1:); rrlvd => rlvd(1:, jl, 1:)
                dd2Wall => d2Wall(:, jl, :); dd2Walld => d2Walld(:, jl, :)
                vvRef => volRef(1:, jl, 1:); ib => iblank(1:, jl, 1:)
            case (kMin)
                ddwd => dwd(1:, 1:, 2, :); ww => w(1:, 1:, 2, :); wwd => wd(1:, 1:, 2, :)
                rrlv => rlv(1:, 1:, 2); rrlvd => rlvd(1:, 1:, 2)
                dd2Wall => d2Wall(:, :, 2); dd2Walld => d2Walld(:, :, 2)
                vvRef => volRef(1:, 1:, 2); ib => iblank(1:, 1:, 2)
            case (kMax)
                ddwd => dwd(1:, 1:, kl, :); ww => w(1:, 1:, kl, :); wwd => wd(1:, 1:, kl, :)
                rrlv => rlv(1:, 1:, kl); rrlvd => rlvd(1:, 1:, kl)
                dd2Wall => d2Wall(:, :, kl); dd2Walld => d2Walld(:, :, kl)
                vvRef => volRef(1:, 1:, kl); ib => iblank(1:, 1:, kl)
            end select

            do j = BCData(nn)%jnEnd, (BCData(nn)%jnBeg + 1), -1
                do i = BCData(nn)%inEnd, (BCData(nn)%inBeg + 1), -1
                    rblank = max(real(ib(i, j), realType), zero)
                    resb = ddwd(i, j, itu1) * vvRef(i, j) * scaleFac * rblank
                    ddwd(i, j, itu1) = zero ! Overwrite in forward -> MUST zero!
                    if (resb == zero) cycle

                    yp = ww(i, j, irho) * dd2Wall(i - 1, j - 1) * viscSubface(nn)%utau(i, j) / rrlv(i, j)
                    call curveTupYpSA_valAndDeriv(yp, tu1p, dtu1p)
                    nuTarget = tu1p * rrlv(i, j) / ww(i, j, irho)

                    wwd(i, j, itu1) = wwd(i, j, itu1) + resb
                    nuTargetb = -resb

                    tu1pb = (rrlv(i, j) / ww(i, j, irho)) * nuTargetb
                    rrlvd(i, j) = rrlvd(i, j) + (tu1p / ww(i, j, irho)) * nuTargetb
                    wwd(i, j, irho) = wwd(i, j, irho) - (nuTarget / ww(i, j, irho)) * nuTargetb

                    ypb = dtu1p * tu1pb
                    wwd(i, j, irho) = wwd(i, j, irho) + (dd2Wall(i - 1, j - 1) * viscSubface(nn)%utau(i, j) / rrlv(i, j)) * ypb
                    if (useSpatial) then
                        dd2Walld(i - 1, j - 1) = dd2Walld(i - 1, j - 1) + &
                            (ww(i, j, irho) * viscSubface(nn)%utau(i, j) / rrlv(i, j)) * ypb
                    end if
                    viscSubfaced(nn)%utau(i, j) = viscSubfaced(nn)%utau(i, j) + &
                        (ww(i, j, irho) * dd2Wall(i - 1, j - 1) / rrlv(i, j)) * ypb
                    rrlvd(i, j) = rrlvd(i, j) - (yp / rrlv(i, j)) * ypb
                end do
            end do
        end do
    end subroutine zeroTurbWallFuncRes_block_b

#endif

end module wallFunc_ad
