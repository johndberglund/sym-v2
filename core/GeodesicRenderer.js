import { GeometryMath } from '../math/GeometryMath.js';
import { EPSILON } from '../math/Constants.js';

export class GeodesicRenderer {
    constructor(projector) {
        this.projector = projector;
    }

    /**
     * Draws a hyperbolic segment PQ using the Vertex-Split Plan with Cubic Beziers.
     */
    drawSegment(ctx, P, Q, k, zoom, metric) {
        const n = GeometryMath.cross(P, Q); // Plane normal
        
        // 1. Straight Line Fast-Path (Metric 0, Klein model, or line through origin)
        if (metric === 0 || k === 0 || Math.abs(n[0]) < EPSILON) {
            const Q_prime = this.projector.project(Q, k, zoom);
            ctx.lineTo(Q_prime.u, Q_prime.v);
            return;
        }

        if (Math.abs(n[0]) < EPSILON && Math.abs(n[1]) < EPSILON && Math.abs(n[2]) < EPSILON) {
            const Q_prime = this.projector.project(Q, k, zoom);
            ctx.lineTo(Q_prime.u, Q_prime.v);
            return;
        }

        // 2. Find Vertex V using triple cross product (point on geodesic closest to origin)
        const m = GeometryMath.cross(n, [1, 0, 0]); // Vector pointing toward the horizon
        const vRaw = GeometryMath.cross(m, n);
        const inner = (metric * vRaw[0] * vRaw[0]) + vRaw[1] * vRaw[1] + vRaw[2] * vRaw[2];
        
        let splitAtVertex = false;
        let V = null;

        if (inner < 0 || (metric === 1 && inner > 0)) {
            const s = (vRaw[0] < 0 ? -1 : 1) / Math.sqrt(Math.abs(inner));
            V = [vRaw[0] * s, vRaw[1] * s, vRaw[2] * s];

            // 3. Betweenness check (Do P and Q lie on opposite sides of the vertex V?)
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
            const B_p = this.projector.project(B, k, zoom);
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

        const Ap = this.projector.project(A, k, zoom);
        const Bp = this.projector.project(B, k, zoom);
        
        // 1. Calculate analytic screen-space tangent rays
        const tA = this.getScreenTangent(A, TA, k, zoom);
        const tB = this.getScreenTangent(B, TB, k, zoom);

        // 2. Find the 2D intersection C of the two tangent lines
        // Line A: Ap + t*tA, Line B: Bp + s*tB
        const ctrl = this.getIntersect(Ap, tA, Bp, tB);
        
        // Fallback to straight line if tangents are parallel or intersection fails
        if (!ctrl) {
            ctx.lineTo(Bp.u, Bp.v);
            return;
        }

        // 3. The 2/3 Rule for converting a quadratic conic to a cubic Bezier
        const cp1 = {
            u: Ap.u + (2/3) * (ctrl.u - Ap.u),
            v: Ap.v + (2/3) * (ctrl.v - Ap.v)
        };
        const cp2 = {
            u: Bp.u + (2/3) * (ctrl.u - Bp.u),
            v: Bp.v + (2/3) * (ctrl.v - Bp.v)
        };

        // VISUAL DEBUG: Draw Tangent Handles
        ctx.save();
        ctx.setLineDash([2, 2]);
        ctx.lineWidth = 1;
        
        const pathA = new Path2D();
        pathA.moveTo(Ap.u, Ap.v);
        pathA.lineTo(cp1.u, cp1.v);
        ctx.strokeStyle = 'rgba(255,0,0,0.4)';
        ctx.stroke(pathA);

        const pathB = new Path2D();
        pathB.moveTo(Bp.u, Bp.v);
        pathB.lineTo(cp2.u, cp2.v);
        ctx.strokeStyle = 'rgba(0,200,0,0.4)';
        ctx.stroke(pathB);
        
        ctx.restore();

        ctx.bezierCurveTo(
            cp1.u, cp1.v,
            cp2.u, cp2.v,
            Bp.u, Bp.v
        );
    }

    /**
     * Projects a 3D manifold tangent vector to 2D screen tangent space.
     */
    getScreenTangent(v, T, k, zoom) {
        const d = v[0] + k;
        const factor = (this.projector.r * zoom) / (d * d);
        // Derivative of P(v) = [v1*f, -v2*f] w.r.t parameter s
        return [
            factor * (T[1] * d - v[1] * T[0]),
            -factor * (T[2] * d - v[2] * T[0])
        ];
    }

    /**
     * Finds the intersection of two 2D rays: p1 + t*v1 and p2 + s*v2
     */
    getIntersect(p1, v1, p2, v2) {
        const det = v2[0] * v1[1] - v2[1] * v1[0];
        if (Math.abs(det) < 1e-6) return null; // Parallel

        const t = (v2[0] * (p2.v - p1.v) - v2[1] * (p2.u - p1.u)) / det;
        // Return the intersection point
        return { u: p1.u + t * v1[0], v: p1.v + t * v1[1] };
    }

    lighten(hex) {
        // Simple utility to dim the color for the back of the sphere
        return hex + "44"; // Add 25% alpha
    }
}