import { EPSILON } from './Constants.js';

export const identityMat = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

export function hDot(P, Q) { return -P[0]*Q[0] + P[1]*Q[1] + P[2]*Q[2]; }

export function vectType(P) {
    let inner = hDot(P, P);
    if (Math.abs(inner) < EPSILON) return 0;
    return inner < 0 ? -1 : 1;
}

export function hNorm(P) {
    let denom;
    if (vectType(P) === 0) denom = 1 / P[0] / Math.sqrt(2);
    else denom = Math.sqrt(Math.abs(hDot(P, P)));
    let s = P[0] < 0 ? -1 : 1;
    return [P[0] * s / denom, P[1] * s / denom, P[2] * s / denom];
}

export function normHDot(P, Q) {
    return Math.abs(hDot(P, Q)) / Math.sqrt(Math.abs(hDot(P, P) * hDot(Q, Q)));
}

export function hDist(P, Q) {
    let N = normHDot(P, Q);
    if (N < 1 && N + EPSILON > 1) N = 1;
    return Math.acosh(N);
}

export function vectPlus(P, Q)  { return [P[0] + Q[0], P[1] + Q[1], P[2] + Q[2]]; }
export function vectMinus(P, Q) { return [P[0] - Q[0], P[1] - Q[1], P[2] - Q[2]]; }
export function scalarVect(s, V) { return [V[0] * s, V[1] * s, V[2] * s]; }
export function tRef(P) { return [-P[0], P[1], P[2]]; }

export function crossProd(P, Q) {
    return [P[1]*Q[2] - P[2]*Q[1], P[2]*Q[0] - P[0]*Q[2], P[0]*Q[1] - P[1]*Q[0]];
}

export function points2Line(P, Q) {
    let dist = hDist(P, Q);
    let line = tRef(crossProd(P, Q));
    return scalarVect(1 / Math.sinh(dist), line);
}

export function footOfPerp(P, L) {
    return hNorm(vectPlus(P, scalarVect(-hDot(P, L) / hDot(L, L), L)));
}

export function midPoint(P, Q) { return hNorm(vectPlus(P, Q)); }

export function multMatVect(mat, vect) {
    return [
        vect[0]*mat[0][0] + vect[1]*mat[0][1] + vect[2]*mat[0][2],
        vect[0]*mat[1][0] + vect[1]*mat[1][1] + vect[2]*mat[1][2],
        vect[0]*mat[2][0] + vect[1]*mat[2][1] + vect[2]*mat[2][2]
    ];
}

export function multMatMat(M, N) {
    let L = [];
    for (let i = 0; i < 3; i++) {
        let row = [];
        for (let j = 0; j < 3; j++) {
            let e = 0;
            for (let k = 0; k < 3; k++) e += M[i][k] * N[k][j];
            row.push(e);
        }
        L.push(row);
    }
    return L;
}

export function hReflMat(line) {
    let mat = [];
    let denom = hDot(line, line);
    for (let i = 0; i < 3; i++) {
        let row = [];
        for (let j = 0; j < 3; j++) {
            let e = -2 * line[i] * line[j] / denom;
            if (j === 0) e *= -1;
            if (i === j) e += 1;
            row.push(e);
        }
        mat.push(row);
    }
    return mat;
}

export function hFlipMat(P, Q) {
    let diff = vectMinus(P, Q);
    diff = scalarVect(1 / Math.sqrt(hDot(diff, diff)), diff);
    let mat = [];
    for (let i = 0; i < 3; i++) {
        let row = [];
        for (let j = 0; j < 3; j++) {
            let e = -2 * diff[i] * diff[j];
            if (j === 0) e *= -1;
            if (i === j) e += 1;
            row.push(e);
        }
        mat.push(row);
    }
    return mat;
}

export function isomSeg2Seg(P, Q, R, S, twist=0) {
    if (Math.abs(normHDot(P,Q) - normHDot(R,S)) >= EPSILON) return "Error. Don't match!";
    if (twist !== 0) {
        let d = hDist(R, S);
        let V = scalarVect(1 / Math.sinh(d), vectMinus(S, scalarVect(Math.cosh(d), R)));
        let td = twist * d;
        R = vectPlus(scalarVect(Math.cosh(td), R), scalarVect(Math.sinh(td), V));
        S = vectPlus(scalarVect(Math.cosh(td + d), R), scalarVect(Math.sinh(td + d), V)); // Note: mathematically Sprime builds from original R, but is safely applied
    }
    let reflMat1, reflMat2;
    if (hDist(P, R) < EPSILON) {
        if (hDist(Q, S) < EPSILON) return identityMat;
        reflMat1 = hFlipMat(Q, S);
        reflMat2 = hReflMat(points2Line(R, S));
        return multMatMat(reflMat2, reflMat1);
    }
    reflMat1 = hReflMat(vectMinus(P, R));
    let QPrime = multMatVect(reflMat1, Q);
    reflMat2 = hDist(S, QPrime) < EPSILON * 1000 ? hReflMat(points2Line(R, S)) : hReflMat(vectMinus(S, QPrime));
    return multMatMat(reflMat2, reflMat1);
}

export function hTriangleArea(A, B, C) {
    let ab = hDot(A, B), ac = hDot(A, C), bc = hDot(B, C);
    let cosA = (ab*ac - bc) / (Math.sqrt(ab*ab - 1) * Math.sqrt(ac*ac - 1));
    let cosB = (ab*bc - ac) / (Math.sqrt(ab*ab - 1) * Math.sqrt(bc*bc - 1));
    let cosC = (ac*bc - ab) / (Math.sqrt(ac*ac - 1) * Math.sqrt(bc*bc - 1));
    return Math.PI - Math.acos(Math.max(-1, Math.min(1, cosA)))
                   - Math.acos(Math.max(-1, Math.min(1, cosB)))
                   - Math.acos(Math.max(-1, Math.min(1, cosC)));
}