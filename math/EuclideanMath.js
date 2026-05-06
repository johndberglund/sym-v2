import { EPSILON } from './Constants.js';

// Maps segment P->Q to R->S preserving orientation.
// Expects homogenous Euclidean coordinates: [1, x, y]
export function eIsomSeg2Seg(P, Q, R, S) {
    let dx = Q[1] - P[1], dy = Q[2] - P[2];
    let ex = S[1] - R[1], ey = S[2] - R[2];
    let len2 = dx * dx + dy * dy;
    if (len2 < EPSILON) return [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let cosT = (dx * ex + dy * ey) / len2;
    let sinT = (dx * ey - dy * ex) / len2;
    let tx = R[1] - cosT * P[1] + sinT * P[2];
    let ty = R[2] - sinT * P[1] - cosT * P[2];
    return [
        [1, 0, 0],
        [tx, cosT, -sinT],
        [ty, sinT, cosT]
    ];
}

export function eIsomSeg2SegFlip(P, Q, R, S) {
    let dx = Q[1] - P[1], dy = Q[2] - P[2];
    let ex = S[1] - R[1], ey = S[2] - R[2];
    let uLen = Math.sqrt(dx * dx + dy * dy), vLen = Math.sqrt(ex * ex + ey * ey);
    if (uLen < EPSILON || vLen < EPSILON) return [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let ux = dx / uLen, uy = dy / uLen, vx = ex / vLen, vy = ey / vLen;
    let m00 = vx * ux - vy * uy, m01 = vy * ux + vx * uy;
    let tx = R[1] - m00 * P[1] - m01 * P[2];
    let ty = R[2] - m01 * P[1] + m00 * P[2];
    return [[1, 0, 0], [tx, m00, m01], [ty, m01, -m00]];
}