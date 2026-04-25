import { GeometryMath } from '../math/GeometryMath.js';
import { EPSILON } from '../math/Constants.js';

export class GeodesicRenderer {
    constructor(projector, epsilon = EPSILON) {
        this.projector = projector;
        this.eps = epsilon;
    }

    /**
     * Draws a hyperbolic segment PQ using the Vertex-Split Plan.
     */
    drawSegment(ctx, P, Q, k, zoom) {
        const n = GeometryMath.cross(P, Q); // Plane normal
        const P_prime = this.projector.project(P, k, zoom);
        const Q_prime = this.projector.project(Q, k, zoom);

        // 1. Straight Line Fast-Path
        if (k === 0 || Math.abs(n[0]) < this.eps) { // k=0 (Klein) or line passes through t-axis
            ctx.lineTo(Q_prime.u, Q_prime.v);
            return;
        }

        // 2. Find Vertex V using triple cross product
        const m = GeometryMath.cross(n, [1, 0, 0]); // Horizon vector
        const vRaw = GeometryMath.cross(m, n);
        
        // Minkowski normalization for vertex
        const inner = -vRaw[0] * vRaw[0] + vRaw[1] * vRaw[1] + vRaw[2] * vRaw[2];
        if (inner >= 0) { // Should not happen for hyperbolic lines on the hyperboloid
            ctx.lineTo(Q_prime.u, Q_prime.v);
            return;
        }
        const s = (vRaw[0] < 0 ? -1 : 1) / Math.sqrt(Math.abs(inner));
        const V = [vRaw[0] * s, vRaw[1] * s, vRaw[2] * s];

        // 3. Betweenness check using dot product with horizon m
        // This checks if P and Q are on opposite sides of the vertex V
        const dotP = P[1] * m[1] + P[2] * m[2]; 
        const dotQ = Q[1] * m[1] + Q[2] * m[2]; 

        if (dotP * dotQ < 0) {
            // Split at vertex
            this.drawBezierPart(ctx, P, V, n, k, zoom);
            this.drawBezierPart(ctx, V, Q, n, k, zoom);
        } else {
            // Single segment
            this.drawBezierPart(ctx, P, Q, n, k, zoom);
        }
    }

    /**
     * Draws a single quadratic Bezier part between two points.
     */
    drawBezierPart(ctx, A, B, n, k, zoom) {
        const A_p = this.projector.project(A, k, zoom);
        const B_p = this.projector.project(B, k, zoom);

        // Get 2D tangent directions
        const T_A = GeometryMath.getMinkowskiTangent(A, n);
        const T_B = GeometryMath.getMinkowskiTangent(B, n);

        const A_next_p = this.projector.project([A[0]+T_A[0], A[1]+T_A[1], A[2]+T_A[2]], k, zoom);
        const B_next_p = this.projector.project([B[0]+T_B[0], B[1]+T_B[1], B[2]+T_B[2]], k, zoom);

        const ctrl = this.getIntersect(
            A_p, A_next_p,
            B_p, B_next_p
        );

        if (ctrl) {
            ctx.quadraticCurveTo(ctrl.u, ctrl.v, B_p.u, B_p.v);
        } else {
            ctx.lineTo(B_p.u, B_p.v);
        }
    }

    /**
     * 2D Line-Line Intersection (Cramer's Rule)
     */
    getIntersect(p1, p2, p3, p4) {
        const den = (p1.u - p2.u) * (p3.v - p4.v) - (p1.v - p2.v) * (p3.u - p4.u);
        if (Math.abs(den) < 1e-9) return null;

        const t = (p1.u * p2.v - p1.v * p2.u);
        const u = (p3.u * p4.v - p3.v * p4.u);

        const intersectU = (t * (p3.u - p4.u) - (p1.u - p2.u) * u) / den;
        const intersectV = (t * (p3.v - p4.v) - (p1.v - p2.v) * u) / den;
        
        // Safety: fallback if control point is ridiculously far
        if (Math.abs(intersectU) > 1e6 || Math.abs(intersectV) > 1e6) return null;

        return { u: intersectU, v: intersectV };
    }

    lighten(hex) {
        // Simple utility to dim the color for the back of the sphere
        return hex + "44"; // Add 25% alpha
    }
}