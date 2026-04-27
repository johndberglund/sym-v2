import { EPSILON } from './Constants.js';

/**
 * Unified Linear Algebra for Cayley-Klein Geometries
 * epsilon = -1: Hyperbolic (Minkowski)
 * epsilon =  0: Euclidean (Homogeneous)
 * epsilon =  1: Spherical (Orthogonal)
 */
export class GeometryMath {
    constructor(metric = -1) {
        this.metric = metric;
    }

    /**
     * Unified Inner Product: ε*u0*v0 + u1*v1 + u2*v2
     */
    static dot(u, v, metric = -1) {
        return (metric * u[0] * v[0]) + (u[1] * v[1]) + (u[2] * v[2]);
    }

    /**
     * Normalizes a vector based on the metric.
     * Pulls points back onto the sphere or hyperboloid surface.
     */
    static normalize(v, metric = -1) {
        if (metric === 0) return [1, v[1], v[2]];
        const d = this.dot(v, v, metric);
        const len = Math.sqrt(Math.abs(d));
        let s = 1 / len;
        if (metric === -1 && v[0] < 0) s = -s;
        return [v[0] * s, v[1] * s, v[2] * s];
    }

    static tRef(v) {
        return [-v[0], v[1], v[2]];
    }

    static cross(a, b) {
        return [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]
        ];
    }

    /**
     * Metric-aware Tangent: T = (metric * A0, A1, A2) x n
     */
    static getTangent(v, normal, metric) {
        const vStar = [metric * v[0], v[1], v[2]];
        return this.cross(vStar, normal);
    }

    static multMatVect(M, v) {
        return [
            v[0] * M[0][0] + v[1] * M[0][1] + v[2] * M[0][2],
            v[0] * M[1][0] + v[1] * M[1][1] + v[2] * M[1][2],
            v[0] * M[2][0] + v[1] * M[2][1] + v[2] * M[2][2]
        ];
    }

    static multMatMat(M, N) {
        const L = [];
        for (let i = 0; i < 3; i++) {
            let row = [];
            for (let j = 0; j < 3; j++) {
                let e = 0; for (let k = 0; k < 3; k++) e += M[i][k] * N[k][j];
                row.push(e);
            }
            L.push(row);
        }
        return L;
    }

    /**
     * Fast Inverse for S and H using Metric Transposition
     * For O(2,1) and SO(3): M^-1 = η M^T η
     */
    static inverse(M, metric = -1) {
        if (metric === 0) return this.euclideanInverse(M);
        const e = metric;
        return [
            [M[0][0],     e * M[1][0], e * M[2][0]],
            [e * M[0][1], M[1][1],     M[2][1]], 
            [e * M[0][2], M[1][2],     M[2][2]]
        ];
    }

    static euclideanInverse(M) {
        const det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
        if (Math.abs(det) < EPSILON) return [[1,0,0],[0,1,0],[0,0,1]];
        return [
            [M[1][1]/det, -M[0][1]/det, (M[0][1]*M[1][2] - M[1][1]*M[0][2])/det],
            [-M[1][0]/det, M[0][0]/det, (M[1][0]*M[0][2] - M[0][0]*M[1][2])/det],
            [0, 0, 1]
        ];
    }
}