import { GeometryMath } from '../math/GeometryMath.js';
import { EPSILON } from '../math/Constants.js';

export class GeodesicRenderer {
    constructor(projector) {
        this.projector = projector;
    }

    /**
     * Draws a hyperbolic segment PQ using the Vertex-Split Plan with Cubic Beziers.
     */
    drawSegment(ctx, P, Q, k, zoom, metric, zPass = 0) {
        // 0. Intrinsic Split for Spherical Geodesics (Eliminates Bezier wobbling during rotation)
        if (metric === 1) {
            const dotPQ = Math.max(-1, Math.min(1, P[0]*Q[0] + P[1]*Q[1] + P[2]*Q[2]));
            const d = Math.acos(dotPQ);
            if (d > 0.4) { // Split if arc is > ~23 degrees
                const sum = [P[0]+Q[0], P[1]+Q[1], P[2]+Q[2]];
                const len = Math.sqrt(sum[0]*sum[0] + sum[1]*sum[1] + sum[2]*sum[2]);
                const M = [sum[0]/len, sum[1]/len, sum[2]/len];
                this.drawSegment(ctx, P, M, k, zoom, metric, zPass);
                this.drawSegment(ctx, M, Q, k, zoom, metric, zPass);
                return;
            }
        }

        // 1. Equator Split for Spherical Geodesics crossing the horizon
        if (metric === 1 && P[0] * Q[0] < -EPSILON) {
            const n = GeometryMath.cross(P, Q);
            const m = GeometryMath.cross(n, [1, 0, 0]);
            const magM = Math.sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]);
            if (magM > EPSILON) {
                let E = [0, m[1] / magM, m[2] / magM];
                const sum = [P[0] + Q[0], P[1] + Q[1], P[2] + Q[2]];
                if (E[1] * sum[1] + E[2] * sum[2] < 0) E = [0, -E[1], -E[2]];
                
                this.drawSegment(ctx, P, E, k, zoom, metric, zPass);
                this.drawSegment(ctx, E, Q, k, zoom, metric, zPass);
                return;
            }
        }

        // 1.5 zPass Filtering (ONLY for spherical lines that don't cross equator)
        if (zPass !== 0 && metric === 1) {
            const isFront = (P[0] + Q[0]) >= -EPSILON;
            if ((zPass === 1 && !isFront) || (zPass === -1 && isFront)) {
                // Skip drawing, but move pen
                const Q_p = this.projector.project(Q, k, zoom, metric);
                ctx.moveTo(Q_p.u, Q_p.v);
                return;
            }
        }

        const n = GeometryMath.cross(P, Q); // Plane normal
        
        // 2. Straight Line Fast-Path (Metric 0, Klein model, or line through origin)
        if (metric === 0 || k === 0 || Math.abs(n[0]) < EPSILON) {
            const Q_prime = this.projector.project(Q, k, zoom, metric);
            ctx.lineTo(Q_prime.u, Q_prime.v);
            return;
        }

        if (Math.abs(n[0]) < EPSILON && Math.abs(n[1]) < EPSILON && Math.abs(n[2]) < EPSILON) {
            const Q_prime = this.projector.project(Q, k, zoom, metric);
            ctx.lineTo(Q_prime.u, Q_prime.v);
            return;
        }

        // 3. Find Vertex V using triple cross product (point on geodesic closest to origin)
        const m = GeometryMath.cross(n, [1, 0, 0]); // Vector pointing toward the horizon
        const vRaw = GeometryMath.cross(m, n);
        const inner = (metric * vRaw[0] * vRaw[0]) + vRaw[1] * vRaw[1] + vRaw[2] * vRaw[2];
        
        let splitAtVertex = false;
        let V = null;

        if (metric === -1 && inner < 0) {
            let s = 1 / Math.sqrt(Math.abs(inner));
            V = [vRaw[0] * s, vRaw[1] * s, vRaw[2] * s];
            
            // Correct orientation of the split vertex
            if (V[0] < 0) V = [-V[0], -V[1], -V[2]];

            // 4. Betweenness check (Do P and Q lie on opposite sides of the vertex V?)
            const dotP = P[1] * m[1] + P[2] * m[2];
            const dotQ = Q[1] * m[1] + Q[2] * m[2];
            if (dotP * dotQ < 0) splitAtVertex = true;
        }

        if (splitAtVertex) {
            this.drawCubicBezierPart(ctx, P, V, k, zoom, metric);
            this.drawCubicBezierPart(ctx, V, Q, k, zoom, metric);
        } else {
            this.drawCubicBezierPart(ctx, P, Q, k, zoom, metric);
        }
    }

    /**
     * Draws a cubic Bezier approximation of a geodesic arc.
     */
    drawCubicBezierPart(ctx, A, B, k, zoom, metric) {
        const dotAB = (metric * A[0] * B[0]) + A[1] * B[1] + A[2] * B[2];
        let d, mag;

        if (metric === -1) {
            const coshD = Math.max(1, -dotAB);
            d = Math.acosh(coshD);
            mag = Math.sinh(d);
        } else {
            const cosD = Math.max(-1, Math.min(1, dotAB));
            d = Math.acos(cosD);
            mag = Math.sin(d);
        }

        if (d < EPSILON) {
            const B_p = this.projector.project(B, k, zoom, metric);
            ctx.lineTo(B_p.u, B_p.v);
            return;
        }

        // Analytical 3D Tangents at A and B (oriented toward each other)
        const TA = [
            (B[0] - metric * dotAB * A[0]) / mag,
            (B[1] - metric * dotAB * A[1]) / mag,
            (B[2] - metric * dotAB * A[2]) / mag
        ];
        
        const TB = [
            (A[0] - metric * dotAB * B[0]) / mag,
            (A[1] - metric * dotAB * B[1]) / mag,
            (A[2] - metric * dotAB * B[2]) / mag
        ];

        const Ap = this.projector.project(A, k, zoom, metric);
        const Bp = this.projector.project(B, k, zoom, metric);
        
        // 1. Calculate analytic screen-space tangent rays
        const tA = this.getScreenTangent(A, TA, k, zoom, metric);
        const tB = this.getScreenTangent(B, TB, k, zoom, metric);

        // 2. Optimal rule for mapping arc length to Cubic Bezier control points
        let alpha;
        if (metric === 1) {
            // Exact Bezier approximation for a circular arc
            alpha = (4 / 3) * Math.tan(d / 4);
        } else {
            // Vertex-split approximation for hyperbolic geodesics
            alpha = d / 3;
        }
        
        const cp1 = {
            u: Ap.u + alpha * tA[0],
            v: Ap.v + alpha * tA[1]
        };
        const cp2 = {
            u: Bp.u + alpha * tB[0],
            v: Bp.v + alpha * tB[1]
        };

        ctx.bezierCurveTo(
            cp1.u, cp1.v,
            cp2.u, cp2.v,
            Bp.u, Bp.v
        );
    }

    /**
     * Projects a 3D manifold tangent vector to 2D screen tangent space.
     */
    getScreenTangent(v, T, k, zoom, metric) {
        if (metric !== -1) {
            const factor = this.projector.r * zoom;
            return [factor * T[1], -factor * T[2]];
        }
        // Denominator logic must match Projector.project
        const d = v[0] + k;
        const factor = (this.projector.r * zoom) / (d * d);
        // Derivative of P(v) = [v1*f, -v2*f] w.r.t parameter s
        return [
            factor * (T[1] * d - v[1] * T[0]),
            -factor * (T[2] * d - v[2] * T[0])
        ];
    }

    lighten(hex) {
        // Simple utility to dim the color for the back of the sphere
        return hex + "44"; // Add 25% alpha
    }
}