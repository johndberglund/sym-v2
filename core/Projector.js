import { GeometryMath } from '../math/GeometryMath.js';
import { EPSILON } from '../math/Constants.js';

export class Projector {
    constructor(scrCenterX, scrCenterY, scrRadius, offX = 0, offY = 0) {
        this.cx = scrCenterX;
        this.cy = scrCenterY;
        this.r = scrRadius;
        this.offX = offX;
        this.offY = offY;
    }

    /**
     * Generalized Radial Projection: [t, x, y] -> [u, v]
     * k = 0: Klein, k = -1: Poincare
     */
    project(v3, k, zoom = 1) {
        // zoom is now a multiplier for the screen radius (magnification)
        // k is the t-offset for the projection point
        const factor = (this.r * zoom) / (v3[0] + k);
        return {
            u: v3[1] * factor + this.cx + this.offX,
            v: -v3[2] * factor + this.cy + this.offY
        };
    }

    /**
     * Calculates Ellipse parameters for a Hyperbolic Circle
     * Uses the chord-intersection method discussed.
     */
    getEllipseParams(pNear, pFar, k, zoom) {
        const pNearProj = this.project(pNear, k, zoom);
        const pFarProj = this.project(pFar, k, zoom);
        
        // 1. Euclidean Midpoint in UV plane
        const Me_u = (pNearProj.u + pFarProj.u) / 2;
        const Me_v = (pNearProj.v + pFarProj.v) / 2;
        
        // 2. Calculate the radial axis length 'a'
        const a = Math.hypot(pFarProj.u - pNearProj.u, pFarProj.v - pNearProj.v) / 2;
        
        // 3. Solve for b using constant-t vector (d)
        // Since t is constant along this chord for radial alignments
        const t = pNear[0]; 
        const x = (pNear[1] + pFar[1]) / 2; 
        const y = (pNear[2] + pFar[2]) / 2;
        
        // Quadratic solve for lambda on the hyperboloid: x^2 + y^2 - t^2 = -1
        // where x_new = x, y_new = y + lambda
        const targetRadiusSq = t * t - 1;
        const currentRadiusSq = x * x + y * y;
        const lambda = Math.sqrt(Math.max(0, targetRadiusSq - currentRadiusSq));
        
        const pSide3D = [t, x, y + lambda];
        const pSideProj = this.project(pSide3D, k, zoom);
        const b = Math.hypot(pSideProj.u - Me_u, pSideProj.v - Me_v);
        
        // Rotation is the angle of the radial axis from the horizontal
        const rotation = Math.atan2(pFarProj.v - pNearProj.v, pFarProj.u - pNearProj.u);
        return { u: Me_u, v: Me_v, a, b, rotation };
    }

    /**
     * Maps screen pixels [u, v] back to 3D geometry [t, x, y]
     * handles both Hyperbolic (t^2-x^2-y^2=1) and Spherical (x^2+y^2+z^2=1)
     */
    unproject(u, v, k, metric, zoom = 1, backFace = false) {
        const x_scr = (u - this.cx - this.offX) / this.r;
        const y_scr = -(v - this.cy - this.offY) / this.r;

        // Divide out the zoom (magnification) before solving the intersection
        const x_norm = x_scr / zoom;
        const y_norm = y_scr / zoom;
        const r2 = x_norm * x_norm + y_norm * y_norm;
        const dist = k; // Geometry is only determined by k

        if (metric === -1) { // Hyperbolic
            // Point must be inside the Poincare/Klein disk limit
            if (r2 >= 1 - EPSILON) return null; 

            const a = 1 - r2;
            const b = -2 * r2 * k;
            const c = -1 - r2 * k * k;
            const disc = b * b - 4 * a * c;
            if (disc < 0 || Math.abs(a) < EPSILON) return null;
            // Always take the positive root for the top sheet of the hyperboloid
            const t = (a > 0) ? (-b + Math.sqrt(disc)) / (2 * a) : (-b - Math.sqrt(disc)) / (2 * a);
            return [t, x_norm * (t + k), y_norm * (t + k)];
        } else { // Spherical/Euclidean
            // Solve: z^2 + (x_norm*(z+k))^2 + (y_norm*(z+k))^2 = 1
            const a = 1 + r2;
            const b = 2 * r2 * k;
            const c = r2 * k * k - 1;
            const discriminant = Math.sqrt(Math.max(0, b * b - 4 * a * c));
            // We want z=1 to be the 'front' relative to the projection point at z=-k
            const z = (backFace ? (-b - discriminant) : (-b + discriminant)) / (2 * a);
            return [z, x_norm * (z + k), y_norm * (z + k)];
        }
    }

    /**
     * Calculates ellipse parameters for a circle on a sphere given its normal.
     */
    getEllipseParamsFromNormal(normal, radius) {
        // The 2D rotation of the ellipse on the canvas
        const rotation = Math.atan2(normal[1], normal[0]);
        
        // The "squish" factor: radiusY is scaled by the Z-depth (normal[2])
        const radiusX = radius * this.r;
        const radiusY = radius * this.r * Math.abs(normal[2]);

        const u = this.cx; // Assuming centered for local motifs
        const v = this.cy;

        return { u, v, a: radiusX, b: radiusY, rotation };
    }
}