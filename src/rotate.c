/*
 * rotate() from rotate.c from MCERD, https://github.com/JYU-IBA/mcerd,
 * Some modifications made by Jaakko Julin.
 *
 * MCERD is Copyright (C) 1996-2020  Kai Arstila, 2015-2021 Jaakko Julin
 * and used here under terms of the GNU General Public License v2.
 *
 * For the rest
 *
    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.
 *
 *
 */

#include <math.h>
#include "jibal_units.h"

#define max(A, B)  ((A) > (B)) ? (A) : (B)
#define min(A, B)  ((A) < (B)) ? (A) : (B)

#include "rotate.h"

void rotate(double theta2, double phi2, double theta1, double phi1,
            double *theta, double *phi) {
/*
 *   Definition of the angles: theta2,phi2 is the angle of the
 *   second coordinate system in the first coordinate system.
 *   Theta1,phi1 is the specific direction in the second coordinate
 *   system, which direction in the first system is calculated
 *   in this routine (theta,phi).
 *
 *   This routine cannot be explained easily. Read eg. Goldstein
 *   about the Euler angles and coordinate transforms. Typical
 *   time for understanding this is three days ;-)
 */

    rot_vect r = rot_vect_rotate(theta2, phi2, rot_vect_from_angles(theta1, phi1));
    double rx = r.x, ry = r.y, rz = r.z;
    rz = max(min(rz, 1.0), -1.0);

    *theta = acos(rz);
    if(rx != 0.0 || ry != 0.0) { /* Azimuth is undefined only along z axis */
        *phi = atan2(ry, rx);
    } else {
        *phi = 0.0;
    }
    *phi = fmod(*phi, C_2PI);
    if(*phi < 0.0) { /* Azimuth in [0, 2pi). Taking the absolute value (as before) mirrors directions with negative y. */
        *phi += C_2PI;
    }
}

rot_vect rot_vect_rotate(double theta2, double phi2, rot_vect v) {
    double cosa1 = cos(theta2);
    double sina1 = sin(theta2);
    double sina2 = sin(phi2 + C_PI_2);
    double cosa2 = cos(phi2 + C_PI_2);
    double cosa3 = cosa2;
    double sina3 = -sina2;
    rot_vect r;
    r.x = v.x * (cosa3 * cosa2 - cosa1 * sina2 * sina3) +
          v.y * (-sina3 * cosa2 - cosa1 * sina2 * cosa3) +
          v.z * sina1 * sina2;
    r.y = v.x * (cosa3 * sina2 + cosa1 * cosa2 * sina3) +
          v.y * (-sina3 * sina2 + cosa1 * cosa2 * cosa3) -
          v.z * sina1 * cosa2;
    r.z = v.x * sina1 * sina3 +
          v.y * sina1 * cosa3 +
          v.z * cosa1;
    return r;
}

void rot_vect_to_angles(rot_vect v, double *theta, double *phi) {
    *theta = acos(fmax(fmin(v.z, 1.0), -1.0));
    *phi = (v.x != 0.0 || v.y != 0.0) ? atan2(v.y, v.x) : 0.0;
}

rot_vect rot_vect_deflect(rot_vect v, double theta, double phi) {
    rot_vect e1; /* Unit vector perpendicular to v, e1 and e2 = v x e1 span the plane perpendicular to v */
    if(fabs(v.z) < 0.9) { /* e1 from z axis */
        double n = sqrt(v.x * v.x + v.y * v.y);
        e1 = (rot_vect) {-v.x * v.z / n, -v.y * v.z / n, n};
    } else { /* e1 from x axis */
        double n = sqrt(v.y * v.y + v.z * v.z);
        e1 = (rot_vect) {n, -v.x * v.y / n, -v.x * v.z / n};
    }
    rot_vect e2 = {v.y * e1.z - v.z * e1.y, v.z * e1.x - v.x * e1.z, v.x * e1.y - v.y * e1.x};
    double c = cos(theta), s = sin(theta), cp = cos(phi), sp = sin(phi);
    rot_vect r = {c * v.x + s * (cp * e1.x + sp * e2.x), c * v.y + s * (cp * e1.y + sp * e2.y), c * v.z + s * (cp * e1.z + sp * e2.z)};
    return r;
}

double rot_vect_angle(rot_vect a, rot_vect b) { /* atan2 of cross and dot products is accurate also for small and large angles */
    rot_vect c = {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    return atan2(sqrt(c.x * c.x + c.y * c.y + c.z * c.z), a.x * b.x + a.y * b.y + a.z * b.z);
}

rot_vect rot_vect_from_angles(double theta, double phi) { /* Calculates 3D cartesian unit vector */
    double sintheta = sin(theta);
    double costheta = cos(theta);
    double sinphi = sin(phi);
    double cosphi = cos(phi);
    rot_vect v = {sintheta * cosphi, sintheta * sinphi, costheta};
    return v;
}

double angle_tilt(double theta, double phi, char direction) { /* Directions 'x' and 'y' mean "horizontal" and "vertical", respectively. X and Y angles are measured from Z-axis and are orthogonal. */
    double angle = 0.0;
    rot_vect v = rot_vect_from_angles(theta, phi);
    if(direction == 'x') {
        angle = atan2(v.x, v.z);
    } else if(direction == 'y') {
        angle = atan2(v.y, v.z);
    }
    return angle;
}
