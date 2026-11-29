#ifndef JABS_ROTATE_H
#define JABS_ROTATE_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct rot_vect {
    double x;
    double y;
    double z;
} rot_vect;

void rotate(double theta2, double phi2, double theta1, double phi1, double *theta, double *phi);
rot_vect rot_vect_from_angles(double theta, double phi);
void rot_vect_to_angles(rot_vect v, double *theta, double *phi); /* Inverse of rot_vect_from_angles(), phi in (-pi, pi] */
rot_vect rot_vect_rotate(double theta2, double phi2, rot_vect v); /* Rotation of rotate(), for vectors */
rot_vect rot_vect_deflect(rot_vect v, double theta, double phi); /* Unit vector deflected from unit vector v by angle theta, phi is the azimuthal angle around v */
double rot_vect_angle(rot_vect a, rot_vect b); /* Angle between unit vectors */
double angle_tilt(double theta, double phi, char direction);
#ifdef __cplusplus
}
#endif
#endif // JABS_ROTATE_H
