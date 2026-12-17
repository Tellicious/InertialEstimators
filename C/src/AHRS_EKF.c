/* BEGIN Header */
/**
 ******************************************************************************
 * \file            AHRS_EKF.c
 * \author          Andrea Vivani
 * \brief           Implementation of AV EKF for attitude and heading estimation
 ******************************************************************************
 * \copyright
 *
 * Copyright 2024 Andrea Vivani
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the “Software”), to
 * deal in the Software without restriction, including without limitation the
 * rights to use, copy, modify, merge, publish, distribute, sublicense, and/or
 * sell copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED “AS IS”, WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS
 * IN THE SOFTWARE.
 *
 ******************************************************************************
 */
/* END Header */

/* Includes ------------------------------------------------------------------*/

#include "AHRS_EKF.h"
#include "basicMath.h"
#include "matrix.h"
#include "numMethods.h"

/* Private variables ---------------------------------------------------------*/

static matrix_t
    AHRS_EKF_u; //(Roll=Phi, Pitch=Theta, Yaw=Psi, Xd, Yd, Zd, c_damp, b_az, incl, bconstGx, bconstGy, bconstGz) angles in rad, angular velocities in rad/s, velocities in m/s, c_damp in N*s/m
static matrix_t _A;     //state matrix
static matrix_t _B;     //input matrix
static matrix_t _C_acc; //acceleration output matrix
static matrix_t _C_mag; //magnetic field output matrix
static matrix_t _P;     //expected errors value matrix
static matrix_t _W;     //gyro and acc_z noises covariance matrix (g_x, g_y, g_z, a_z, c_damp, b_az, incl, bconstGx, bconstGy, bconstGz)
static matrix_t _R_acc; //acc_x and acc_y noises covariance matrix
static matrix_t _R_mag; //magnetometer noises covariance matrix
static matrix_t _M;     //temporary matrix
static matrix_t _K;     //gain matrix

/* Support and temporary variables */
static float _r_vxy;
static float _r_vz;
static float _r_vne;
static float _r_vd; //velocities noise covariances
static matrix_t TMP1;
static matrix_t TMP2;
static matrix_t TMP3;
static matrix_t TMP4;
static matrix_t TMP5;

/* Private functions ---------------------------------------------------------*/

/**
 * \brief           Seed the covariance matrix with the initial state uncertainties
 */
static void AHRS_EKF_seedCovariance(void) {
    matrixZeros(&_P);
    _P.data[(0U * AHRS_EKF_STATE_SIZE) + 0U] = configAHRS_EKF_P0_ANGLES_STD * configAHRS_EKF_P0_ANGLES_STD; /* _P(0,0) [0] */
    _P.data[(1U * AHRS_EKF_STATE_SIZE) + 1U] = configAHRS_EKF_P0_ANGLES_STD * configAHRS_EKF_P0_ANGLES_STD; /* _P(1,1) [13] */
    _P.data[(2U * AHRS_EKF_STATE_SIZE) + 2U] = configAHRS_EKF_P0_PSI_STD * configAHRS_EKF_P0_PSI_STD;       /* _P(2,2) [26] */
    _P.data[(3U * AHRS_EKF_STATE_SIZE) + 3U] = configAHRS_EKF_P0_VXY_STD * configAHRS_EKF_P0_VXY_STD;       /* _P(3,3) [39] */
    _P.data[(4U * AHRS_EKF_STATE_SIZE) + 4U] = configAHRS_EKF_P0_VXY_STD * configAHRS_EKF_P0_VXY_STD;       /* _P(4,4) [52] */
    _P.data[(5U * AHRS_EKF_STATE_SIZE) + 5U] = configAHRS_EKF_P0_VZ_STD * configAHRS_EKF_P0_VZ_STD;         /* _P(5,5) [65] */
    _P.data[(6U * AHRS_EKF_STATE_SIZE) + 6U] = configAHRS_EKF_P0_C_DAMP_STD * configAHRS_EKF_P0_C_DAMP_STD; /* _P(6,6) [78] */
    _P.data[(7U * AHRS_EKF_STATE_SIZE) + 7U] = configAHRS_EKF_P0_B_AZ_STD * configAHRS_EKF_P0_B_AZ_STD;     /* _P(7,7) [91] */
    _P.data[(8U * AHRS_EKF_STATE_SIZE) + 8U] = configAHRS_EKF_P0_INCL_STD * configAHRS_EKF_P0_INCL_STD;     /* _P(8,8) [104] */
    _P.data[(9U * AHRS_EKF_STATE_SIZE) + 9U] = configAHRS_EKF_P0_B_G_STD * configAHRS_EKF_P0_B_G_STD;       /* _P(9,9) [117] */
    _P.data[(10U * AHRS_EKF_STATE_SIZE) + 10U] = configAHRS_EKF_P0_B_G_STD * configAHRS_EKF_P0_B_G_STD;     /* _P(10,10) [130] */
    _P.data[(11U * AHRS_EKF_STATE_SIZE) + 11U] = configAHRS_EKF_P0_B_G_STD * configAHRS_EKF_P0_B_G_STD;     /* _P(11,11) [143] */

    return;
}

/* Functions -----------------------------------------------------------------*/
void AHRS_EKF_init(axis3f_t* angles, axis3f_t* velocities) {

    /* Initialize matrices */
    (void)matrixInit(&AHRS_EKF_u, AHRS_EKF_STATE_SIZE, 1);
    (void)matrixInit(&_A, AHRS_EKF_STATE_SIZE, AHRS_EKF_STATE_SIZE);
    (void)matrixInit(&_B, AHRS_EKF_STATE_SIZE, 10);
    (void)matrixInit(&_C_acc, 2, AHRS_EKF_STATE_SIZE);
    (void)matrixInit(&_C_mag, 3, AHRS_EKF_STATE_SIZE);
    (void)matrixInit(&_P, AHRS_EKF_STATE_SIZE, AHRS_EKF_STATE_SIZE);
    (void)matrixInit(&_W, 10, 10);
    (void)matrixInit(&_R_acc, 2, 2);
    (void)matrixInit(&_R_mag, 3, 3);
    (void)matrixInit(&_M, 2, 2);
    (void)matrixInit(&_K, AHRS_EKF_STATE_SIZE, 2);
    (void)matrixInit(&TMP1, AHRS_EKF_STATE_SIZE, 2);
    (void)matrixInit(&TMP2, 2, 2);
    (void)matrixInit(&TMP3, AHRS_EKF_STATE_SIZE, 1);
    (void)matrixInit(&TMP4, AHRS_EKF_STATE_SIZE, AHRS_EKF_STATE_SIZE);
    (void)matrixInit(&TMP5, AHRS_EKF_STATE_SIZE, AHRS_EKF_STATE_SIZE);

    AHRS_EKF_u.data[(0U * 1U) + 0U] = configAHRS_EKF_PHI0;    /* AHRS_EKF_u(0,0) [0] */
    AHRS_EKF_u.data[(1U * 1U) + 0U] = configAHRS_EKF_THETA0;  /* AHRS_EKF_u(1,0) [1] */
    AHRS_EKF_u.data[(2U * 1U) + 0U] = configAHRS_EKF_PSI0;    /* AHRS_EKF_u(2,0) [2] */
    AHRS_EKF_u.data[(6U * 1U) + 0U] = configAHRS_EKF_C_DAMP0; /* AHRS_EKF_u(6,0) [6] */
    AHRS_EKF_u.data[(8U * 1U) + 0U] = configAHRS_EKF_INCL0;   /* AHRS_EKF_u(8,0) [8] */

    _W.data[(0U * 10U) + 0U] = configAHRS_EKF_GXY_NOISE * configAHRS_EKF_LOOP_TIME_S;        /* _W(0,0) [0] */
    _W.data[(1U * 10U) + 1U] = configAHRS_EKF_GXY_NOISE * configAHRS_EKF_LOOP_TIME_S;        /* _W(1,1) [11] */
    _W.data[(2U * 10U) + 2U] = configAHRS_EKF_GZ_NOISE * configAHRS_EKF_LOOP_TIME_S;         /* _W(2,2) [22] */
    _W.data[(3U * 10U) + 3U] = configAHRS_EKF_AZ_NOISE * configAHRS_EKF_LOOP_TIME_S;         /* _W(3,3) [33] */
    _W.data[(4U * 10U) + 4U] = configAHRS_EKF_C_DAMP_NOISE * configAHRS_EKF_LOOP_TIME_S;     /* _W(4,4) [44] */
    _W.data[(5U * 10U) + 5U] = configAHRS_EKF_B_AZ_NOISE * configAHRS_EKF_LOOP_TIME_S;       /* _W(5,5) [55] */
    _W.data[(6U * 10U) + 6U] = configAHRS_EKF_INCL_NOISE * configAHRS_EKF_LOOP_TIME_S;       /* _W(6,6) [66] */
    _W.data[(7U * 10U) + 7U] = configAHRS_EKF_B_G_NOISE * configAHRS_EKF_LOOP_TIME_S;        /* _W(7,7) [77] */
    _W.data[(8U * 10U) + 8U] = configAHRS_EKF_B_G_NOISE * configAHRS_EKF_LOOP_TIME_S;        /* _W(8,8) [88] */
    _W.data[(9U * 10U) + 9U] = configAHRS_EKF_B_G_NOISE * configAHRS_EKF_LOOP_TIME_S;        /* _W(9,9) [99] */
    _R_acc.data[(0U * 2U) + 0U] = configAHRS_EKF_AXY_NOISE / configAHRS_EKF_LOOP_TIME_S;     /* _R_acc(0,0) [0] */
    _R_acc.data[(1U * 2U) + 1U] = configAHRS_EKF_AXY_NOISE / configAHRS_EKF_LOOP_TIME_S;     /* _R_acc(1,1) [3] */
    _R_mag.data[(0U * 3U) + 0U] = configAHRS_EKF_M_NOISE / configAHRS_EKF_MAG_UPDATE_TIME_S; /* _R_mag(0,0) [0] */
    _R_mag.data[(1U * 3U) + 1U] = configAHRS_EKF_M_NOISE / configAHRS_EKF_MAG_UPDATE_TIME_S; /* _R_mag(1,1) [4] */
    _R_mag.data[(2U * 3U) + 2U] = configAHRS_EKF_M_NOISE / configAHRS_EKF_MAG_UPDATE_TIME_S; /* _R_mag(2,2) [8] */

    _r_vxy = configAHRS_EKF_VXY_NOISE;
    _r_vz = configAHRS_EKF_VZ_NOISE;
    _r_vne = configAHRS_EKF_VNE_NOISE;
    _r_vd = configAHRS_EKF_VD_NOISE;

    /* Seed covariance matrix */
    AHRS_EKF_seedCovariance();

    /* Set angles */
    angles->x = AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */                    //u(0,0) is roll according to IMU ref. frame
    angles->y = AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */                    //u(1,0) is pitch according to IMU ref. frame
    angles->z = fmodf(AHRS_EKF_u.data[(2U * 1U) + 0U], constTWOPI); /* AHRS_EKF_u(2,0) [2] */ //u(2,0) is yaw according to IMU ref. frame
    if (angles->z < 0.0f) {
        angles->z += constTWOPI;
    }

    /* Set velocities */
    velocities->x = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->y = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */ //u(4,0) is speed along local y axis according to IMU ref. frame
    velocities->z = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */ //u(5,0) is speed along local z axis according to IMU ref. frame

    return;
}

/*------------------------------------Prediction--------------------------------------------*/
void AHRS_EKF_prediction(float az, axis3f_t gyro) {

    /* Trig functions */
    float sPhi = SIN(AHRS_EKF_u.data[(0U * 1U) + 0U]);   /* AHRS_EKF_u(0,0) [0] */
    float cPhi = COS(AHRS_EKF_u.data[(0U * 1U) + 0U]);   /* AHRS_EKF_u(0,0) [0] */
    float sTheta = SIN(AHRS_EKF_u.data[(1U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1] */
    float cTheta = COS(AHRS_EKF_u.data[(1U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1] */
    /* Keep cos(pitch) away from zero so that 1 / cos(pitch) stays finite at +-90 degrees of pitch */
    if ((cTheta < configAHRS_EKF_C_THETA_MIN) && (cTheta > -configAHRS_EKF_C_THETA_MIN)) {
        cTheta = (cTheta < 0.0f) ? -configAHRS_EKF_C_THETA_MIN : configAHRS_EKF_C_THETA_MIN;
    }
    float inv_cTheta = 1.0f / cTheta;
    float tTheta = sTheta * inv_cTheta;
    float pr = gyro.x - AHRS_EKF_u.data[(9U * 1U) + 0U];  /* AHRS_EKF_u(9,0) [9] */
    float qr = gyro.y - AHRS_EKF_u.data[(10U * 1U) + 0U]; /* AHRS_EKF_u(10,0) [10] */
    float rr = gyro.z - AHRS_EKF_u.data[(11U * 1U) + 0U]; /* AHRS_EKF_u(11,0) [11] */
    float tmp1 = (sPhi * qr) + (cPhi * rr);
    float tmp2 = (cPhi * qr) - (sPhi * rr);

    /* Clamp c_damp to avoid instability */
    AHRS_EKF_u.data[(6U * 1U) + 0U] =
        CONSTRAIN(AHRS_EKF_u.data[(6U * 1U) + 0U], configAHRS_EKF_C_DAMP_MIN, configAHRS_EKF_C_DAMP_MAX); /* AHRS_EKF_u(6,0) [6] */

    /* A matrix */
    //_A.zeros(); //zeros or not?
    _A.data[(0U * AHRS_EKF_STATE_SIZE) + 0U] = 1.0f + configAHRS_EKF_LOOP_TIME_S * tmp2 * tTheta;                   /* _A(0,0) [0] */
    _A.data[(0U * AHRS_EKF_STATE_SIZE) + 1U] = configAHRS_EKF_LOOP_TIME_S * tmp1 * inv_cTheta * inv_cTheta;         /* _A(0,1) [1] */
    _A.data[(0U * AHRS_EKF_STATE_SIZE) + 9U] = -configAHRS_EKF_LOOP_TIME_S;                                         /* _A(0,9) [9] */
    _A.data[(0U * AHRS_EKF_STATE_SIZE) + 10U] = -configAHRS_EKF_LOOP_TIME_S * sPhi * tTheta;                        /* _A(0,10) [10] */
    _A.data[(0U * AHRS_EKF_STATE_SIZE) + 11U] = -configAHRS_EKF_LOOP_TIME_S * cPhi * tTheta;                        /* _A(0,11) [11] */
    _A.data[(1U * AHRS_EKF_STATE_SIZE) + 0U] = -configAHRS_EKF_LOOP_TIME_S * tmp1;                                  /* _A(1,0) [12] */
    _A.data[(1U * AHRS_EKF_STATE_SIZE) + 1U] = 1.0f;                                                                /* _A(1,1) [13] */
    _A.data[(1U * AHRS_EKF_STATE_SIZE) + 10U] = -configAHRS_EKF_LOOP_TIME_S * cPhi;                                 /* _A(1,10) [22] */
    _A.data[(1U * AHRS_EKF_STATE_SIZE) + 11U] = configAHRS_EKF_LOOP_TIME_S * sPhi;                                  /* _A(1,11) [23] */
    _A.data[(2U * AHRS_EKF_STATE_SIZE) + 0U] = configAHRS_EKF_LOOP_TIME_S * tmp2 * inv_cTheta;                      /* _A(2,0) [24] */
    _A.data[(2U * AHRS_EKF_STATE_SIZE) + 1U] = configAHRS_EKF_LOOP_TIME_S * tmp1 * tTheta * inv_cTheta;             /* _A(2,1) [25] */
    _A.data[(2U * AHRS_EKF_STATE_SIZE) + 2U] = 1.0f;                                                                /* _A(2,2) [26] */
    _A.data[(2U * AHRS_EKF_STATE_SIZE) + 10U] = -configAHRS_EKF_LOOP_TIME_S * sPhi * inv_cTheta;                    /* _A(2,10) [34] */
    _A.data[(2U * AHRS_EKF_STATE_SIZE) + 11U] = -configAHRS_EKF_LOOP_TIME_S * cPhi * inv_cTheta;                    /* _A(2,11) [35] */
    _A.data[(3U * AHRS_EKF_STATE_SIZE) + 1U] = -configAHRS_EKF_LOOP_TIME_S * constG * cTheta;                       /* _A(3,1) [37] */
    _A.data[(3U * AHRS_EKF_STATE_SIZE) + 3U] = 1.0f - configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(6U * 1U) + 0U]; /* _A(3,3) [39], AHRS_EKF_u(6,0) [6] */
    _A.data[(3U * AHRS_EKF_STATE_SIZE) + 4U] = configAHRS_EKF_LOOP_TIME_S * rr;                                     /* _A(3,4) [40] */
    _A.data[(3U * AHRS_EKF_STATE_SIZE) + 5U] = -configAHRS_EKF_LOOP_TIME_S * qr;                                    /* _A(3,5) [41] */
    _A.data[(3U * AHRS_EKF_STATE_SIZE) + 6U] = -configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(3U * 1U) + 0U];       /* _A(3,6) [42], AHRS_EKF_u(3,0) [3] */
    _A.data[(3U * AHRS_EKF_STATE_SIZE) + 10U] = configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(5U * 1U) + 0U];       /* _A(3,10) [46], AHRS_EKF_u(5,0) [5] */
    _A.data[(3U * AHRS_EKF_STATE_SIZE) + 11U] = -configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(4U * 1U) + 0U];      /* _A(3,11) [47], AHRS_EKF_u(4,0) [4] */
    _A.data[(4U * AHRS_EKF_STATE_SIZE) + 0U] = configAHRS_EKF_LOOP_TIME_S * constG * cPhi * cTheta;                 /* _A(4,0) [48] */
    _A.data[(4U * AHRS_EKF_STATE_SIZE) + 1U] = -configAHRS_EKF_LOOP_TIME_S * constG * sPhi * sTheta;                /* _A(4,1) [49] */
    _A.data[(4U * AHRS_EKF_STATE_SIZE) + 3U] = -configAHRS_EKF_LOOP_TIME_S * rr;                                    /* _A(4,3) [51] */
    _A.data[(4U * AHRS_EKF_STATE_SIZE) + 4U] = 1.0f - configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(6U * 1U) + 0U]; /* _A(4,4) [52], AHRS_EKF_u(6,0) [6] */
    _A.data[(4U * AHRS_EKF_STATE_SIZE) + 5U] = configAHRS_EKF_LOOP_TIME_S * pr;                                     /* _A(4,5) [53] */
    _A.data[(4U * AHRS_EKF_STATE_SIZE) + 6U] = -configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(4U * 1U) + 0U];       /* _A(4,6) [54], AHRS_EKF_u(4,0) [4] */
    _A.data[(4U * AHRS_EKF_STATE_SIZE) + 9U] = -configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(5U * 1U) + 0U];       /* _A(4,9) [57], AHRS_EKF_u(5,0) [5] */
    _A.data[(4U * AHRS_EKF_STATE_SIZE) + 11U] = configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(3U * 1U) + 0U];       /* _A(4,11) [59], AHRS_EKF_u(3,0) [3] */
    _A.data[(5U * AHRS_EKF_STATE_SIZE) + 0U] = -configAHRS_EKF_LOOP_TIME_S * constG * cTheta * sPhi;                /* _A(5,0) [60] */
    _A.data[(5U * AHRS_EKF_STATE_SIZE) + 1U] = -configAHRS_EKF_LOOP_TIME_S * constG * cPhi * sTheta;                /* _A(5,1) [61] */
    _A.data[(5U * AHRS_EKF_STATE_SIZE) + 3U] = configAHRS_EKF_LOOP_TIME_S * qr;                                     /* _A(5,3) [63] */
    _A.data[(5U * AHRS_EKF_STATE_SIZE) + 4U] = -configAHRS_EKF_LOOP_TIME_S * pr;                                    /* _A(5,4) [64] */
    _A.data[(5U * AHRS_EKF_STATE_SIZE) + 5U] = 1.0f;                                                                /* _A(5,5) [65] */
    _A.data[(5U * AHRS_EKF_STATE_SIZE) + 7U] = -configAHRS_EKF_LOOP_TIME_S;                                         /* _A(5,7) [67] */
    _A.data[(5U * AHRS_EKF_STATE_SIZE) + 9U] = configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(4U * 1U) + 0U];        /* _A(5,9) [69], AHRS_EKF_u(4,0) [4] */
    _A.data[(5U * AHRS_EKF_STATE_SIZE) + 10U] = -configAHRS_EKF_LOOP_TIME_S * AHRS_EKF_u.data[(3U * 1U) + 0U];      /* _A(5,10) [70], AHRS_EKF_u(3,0) [3] */
    _A.data[(6U * AHRS_EKF_STATE_SIZE) + 6U] = 1.0f;                                                                /* _A(6,6) [78] */
    _A.data[(7U * AHRS_EKF_STATE_SIZE) + 7U] = 1.0f;                                                                /* _A(7,7) [91] */
    _A.data[(8U * AHRS_EKF_STATE_SIZE) + 8U] = 1.0f;                                                                /* _A(8,8) [104] */
    _A.data[(9U * AHRS_EKF_STATE_SIZE) + 9U] = 1.0f;                                                                /* _A(9,9) [117] */
    _A.data[(10U * AHRS_EKF_STATE_SIZE) + 10U] = 1.0f;                                                              /* _A(10,10) [130] */
    _A.data[(11U * AHRS_EKF_STATE_SIZE) + 11U] = 1.0f;                                                              /* _A(11,11) [143] */

    /* B matrix */
    //_B.zeros(); //zeros or not?
    _B.data[(0U * 10U) + 0U] = 1.0f;                             /* _B(0,0) [0] */
    _B.data[(0U * 10U) + 1U] = sPhi * tTheta;                    /* _B(0,1) [1] */
    _B.data[(0U * 10U) + 2U] = cPhi * tTheta;                    /* _B(0,2) [2] */
    _B.data[(1U * 10U) + 1U] = cPhi;                             /* _B(1,1) [11] */
    _B.data[(1U * 10U) + 2U] = -sPhi;                            /* _B(1,2) [12] */
    _B.data[(2U * 10U) + 1U] = sPhi * inv_cTheta;                /* _B(2,1) [21] */
    _B.data[(2U * 10U) + 2U] = cPhi * inv_cTheta;                /* _B(2,2) [22] */
    _B.data[(3U * 10U) + 1U] = -AHRS_EKF_u.data[(5U * 1U) + 0U]; /* _B(3,1) [31], AHRS_EKF_u(5,0) [5] */
    _B.data[(3U * 10U) + 2U] = AHRS_EKF_u.data[(4U * 1U) + 0U];  /* _B(3,2) [32], AHRS_EKF_u(4,0) [4] */
    _B.data[(4U * 10U) + 0U] = AHRS_EKF_u.data[(5U * 1U) + 0U];  /* _B(4,0) [40], AHRS_EKF_u(5,0) [5] */
    _B.data[(4U * 10U) + 2U] = -AHRS_EKF_u.data[(3U * 1U) + 0U]; /* _B(4,2) [42], AHRS_EKF_u(3,0) [3] */
    _B.data[(5U * 10U) + 0U] = -AHRS_EKF_u.data[(4U * 1U) + 0U]; /* _B(5,0) [50], AHRS_EKF_u(4,0) [4] */
    _B.data[(5U * 10U) + 1U] = AHRS_EKF_u.data[(3U * 1U) + 0U];  /* _B(5,1) [51], AHRS_EKF_u(3,0) [3] */
    _B.data[(5U * 10U) + 3U] = 1.0f;                             /* _B(5,3) [53] */
    _B.data[(6U * 10U) + 4U] = 1.0f;                             /* _B(6,4) [64] */
    _B.data[(7U * 10U) + 5U] = 1.0f;                             /* _B(7,5) [75] */
    _B.data[(8U * 10U) + 6U] = 1.0f;                             /* _B(8,6) [86] */
    _B.data[(9U * 10U) + 7U] = 1.0f;                             /* _B(9,7) [97] */
    _B.data[(10U * 10U) + 8U] = 1.0f;                            /* _B(10,8) [108] */
    _B.data[(11U * 10U) + 9U] = 1.0f;                            /* _B(11,9) [119] */

    /* Predicted P matrix */
    //P_m = A * P_p * (~A) + B * W * (~B);
    //Q=A*B*W*(~B)*(~A); //with continuous-time A (Ad=I+A*dt), it should be Q=A*B*W*(~B)*(~A)*T_samp but T_samp is already included in _W
    //Q=B*W*(~B); //it should be Q=B*W*(~B)*T_samp but T_samp is already included in _W
    //_P = QuadProd(_A, _P) + QuadProd(_B, _W);
    QuadProd(&_A, &_P, &TMP4);
    matrixCopy(&TMP4, &_P);
    QuadProd(&_B, &_W, &TMP4);
    matrixAdd(&TMP4, &_P, &_P);

    /* Predict state */
    AHRS_EKF_u.data[(0U * 1U) + 0U] += configAHRS_EKF_LOOP_TIME_S * (pr + (tmp1 * tTheta)); /* AHRS_EKF_u(0,0) [0] */
    AHRS_EKF_u.data[(1U * 1U) + 0U] += configAHRS_EKF_LOOP_TIME_S * tmp2;                   /* AHRS_EKF_u(1,0) [1] */
    AHRS_EKF_u.data[(2U * 1U) + 0U] += configAHRS_EKF_LOOP_TIME_S * tmp1 * inv_cTheta;      /* AHRS_EKF_u(2,0) [2] */
    float delta_u3 =
        configAHRS_EKF_LOOP_TIME_S
        * ((AHRS_EKF_u.data[(4U * 1U) + 0U] * rr) - (AHRS_EKF_u.data[(5U * 1U) + 0U] * qr) - (AHRS_EKF_u.data[(6U * 1U) + 0U] * AHRS_EKF_u.data[(3U * 1U) + 0U])
           - (constG * sTheta)); /* AHRS_EKF_u(4,0) [4], AHRS_EKF_u(5,0) [5], AHRS_EKF_u(6,0) [6], AHRS_EKF_u(3,0) [3] */
    float delta_u4 =
        configAHRS_EKF_LOOP_TIME_S
        * ((AHRS_EKF_u.data[(5U * 1U) + 0U] * pr) - (AHRS_EKF_u.data[(3U * 1U) + 0U] * rr) - (AHRS_EKF_u.data[(6U * 1U) + 0U] * AHRS_EKF_u.data[(4U * 1U) + 0U])
           + (constG * sPhi * cTheta)); /* AHRS_EKF_u(5,0) [5], AHRS_EKF_u(3,0) [3], AHRS_EKF_u(6,0) [6], AHRS_EKF_u(4,0) [4] */
    float delta_u5 = configAHRS_EKF_LOOP_TIME_S
                     * (az - AHRS_EKF_u.data[(7U * 1U) + 0U] + (constG * cPhi * cTheta) + (qr * AHRS_EKF_u.data[(3U * 1U) + 0U])
                        - (pr * AHRS_EKF_u.data[(4U * 1U) + 0U])); /* AHRS_EKF_u(7,0) [7], AHRS_EKF_u(3,0) [3], AHRS_EKF_u(4,0) [4] */
    AHRS_EKF_u.data[(3U * 1U) + 0U] += delta_u3;                   /* AHRS_EKF_u(3,0) [3] */
    AHRS_EKF_u.data[(4U * 1U) + 0U] += delta_u4;                   /* AHRS_EKF_u(4,0) [4] */
    AHRS_EKF_u.data[(5U * 1U) + 0U] += delta_u5;                   /* AHRS_EKF_u(5,0) [5] */
    /*ELEM(AHRS_EKF_u, 6,0) += 0;
     ELEM(AHRS_EKF_u, 7,0) += 0;
     ELEM(AHRS_EKF_u, 8,0) += 0;
     ELEM(AHRS_EKF_u, 9,0) += 0;
     ELEM(AHRS_EKF_u, 10,0) += 0;
     ELEM(AHRS_EKF_u, 11,0) += 0;*/

    return;
}

/*---------------------------------Update with accel---------------------------------------*/
void AHRS_EKF_updateAccel(axis3f_t* angles, axis3f_t* velocities, axis3f_t accel) {
    matrix_t deltaM;
    (void)matrixInit(&deltaM, 2, 1);

    /* C matrix */
    //_C.zeros(); //zeros or not?
    _C_acc.data[(0U * AHRS_EKF_STATE_SIZE) + 3U] = -AHRS_EKF_u.data[(6U * 1U) + 0U]; /* _C_acc(0,3) [3], AHRS_EKF_u(6,0) [6] */
    _C_acc.data[(0U * AHRS_EKF_STATE_SIZE) + 6U] = -AHRS_EKF_u.data[(3U * 1U) + 0U]; /* _C_acc(0,6) [6], AHRS_EKF_u(3,0) [3] */
    _C_acc.data[(1U * AHRS_EKF_STATE_SIZE) + 4U] = -AHRS_EKF_u.data[(6U * 1U) + 0U]; /* _C_acc(1,4) [16], AHRS_EKF_u(6,0) [6] */
    _C_acc.data[(1U * AHRS_EKF_STATE_SIZE) + 6U] = -AHRS_EKF_u.data[(4U * 1U) + 0U]; /* _C_acc(1,6) [18], AHRS_EKF_u(4,0) [4] */

    /* Delta measures */
    deltaM.data[(0U * 1U) + 0U] =
        accel.x + AHRS_EKF_u.data[(6U * 1U) + 0U] * AHRS_EKF_u.data[(3U * 1U) + 0U]; /* deltaM(0,0) [0], AHRS_EKF_u(6,0) [6], AHRS_EKF_u(3,0) [3] */
    deltaM.data[(1U * 1U) + 0U] =
        accel.y + AHRS_EKF_u.data[(6U * 1U) + 0U] * AHRS_EKF_u.data[(4U * 1U) + 0U]; /* deltaM(1,0) [1], AHRS_EKF_u(6,0) [6], AHRS_EKF_u(4,0) [4] */

    /* Gain matrix K */
    //_M = QuadProd(_C, _P) + _R;
    QuadProd(&_C_acc, &_P, &_M);
    matrixAdd(&_M, &_R_acc, &_M);
    //_K = _P * (~_C) * (!_M);
    matrixMult_rhsT(&_P, &_C_acc, &TMP1); //TMP1 contains _P * (~_C)
    //(void)matrixInversed_SPD(&_M, &TMP2); //TMP2 contains (!_M)
    (void)matrixInversed_SPD2x2(&_M, &TMP2); //TMP2 contains (!_M)

    /* Innovation gate on NIS = νᵀM⁻¹ν */
    float d0 = deltaM.data[(0U * 1U) + 0U]; /* deltaM(0,0) [0] */
    float d1 = deltaM.data[(1U * 1U) + 0U]; /* deltaM(1,0) [1] */
    float nis = (d0 * ((TMP2.data[(0U * 2U) + 0U] * d0) + (TMP2.data[(0U * 2U) + 1U] * d1)))
                + (d1 * ((TMP2.data[(1U * 2U) + 0U] * d0) + (TMP2.data[(1U * 2U) + 1U] * d1))); /* TMP2(0,0) [0], TMP2(0,1) [1], TMP2(1,0) [2], TMP2(1,1) [3] */
    if (nis <= configAHRS_EKF_NIS_GATE_2DOF) {
        matrixMult(&TMP1, &TMP2, &_K);

        /* Correct state vector */
        //u += _K * deltaM
        matrixMult(&_K, &deltaM, &TMP3);
        matrixAdd(&AHRS_EKF_u, &TMP3, &AHRS_EKF_u);

        /* Updated P matrix */
        //_P -= _K * _C * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&_K, &_C_acc, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */                    //u(0,0) is roll according to IMU ref. frame
    angles->y = AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */                    //u(1,0) is pitch according to IMU ref. frame
    angles->z = fmodf(AHRS_EKF_u.data[(2U * 1U) + 0U], constTWOPI); /* AHRS_EKF_u(2,0) [2] */ //u(2,0) is yaw according to IMU ref. frame
    if (angles->z < 0.0f) {
        angles->z += constTWOPI;
    }

    /* Set velocities */
    velocities->x = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->y = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */ //u(4,0) is speed along local y axis according to IMU ref. frame
    velocities->z = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */ //u(5,0) is speed along local z axis according to IMU ref. frame

    (void)matrixDelete(&deltaM);
    return;
}

//-----------------------------------Update with mag-----------------------------------------//
void AHRS_EKF_updateMag(axis3f_t* angles, axis3f_t* velocities, axis3f_t mag) {
    matrix_t deltaM;
    matrix_t M_mag;
    matrix_t TMP1_mag;
    matrix_t TMP2_mag;
    matrix_t K_mag;

    /* Discard the reading if it is not usable */
    float norm2 = (mag.x * mag.x) + (mag.y * mag.y) + (mag.z * mag.z);
    if (isnan(norm2) || isinf(norm2) || (norm2 <= 0.0f)) {
        /* Set angles */
        angles->x = AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */                    //u(0,0) is roll according to IMU ref. frame
        angles->y = AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */                    //u(1,0) is pitch according to IMU ref. frame
        angles->z = fmodf(AHRS_EKF_u.data[(2U * 1U) + 0U], constTWOPI); /* AHRS_EKF_u(2,0) [2] */ //u(2,0) is yaw according to IMU ref. frame
        if (angles->z < 0.0f) {
            angles->z += constTWOPI;
        }

        /* Set velocities */
        velocities->x = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
        velocities->y = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */ //u(4,0) is speed along local y axis according to IMU ref. frame
        velocities->z = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */ //u(5,0) is speed along local z axis according to IMU ref. frame

        return;
    }

    (void)matrixInit(&deltaM, 3, 1);
    (void)matrixInit(&M_mag, 3, 3);
    (void)matrixInit(&TMP1_mag, AHRS_EKF_STATE_SIZE, 3);
    (void)matrixInit(&TMP2_mag, 3, 3);
    (void)matrixInit(&K_mag, AHRS_EKF_STATE_SIZE, 3);

    /* Normalize readings */
    float invNorm = INVSQRT(norm2);
    mag.x *= invNorm;
    mag.y *= invNorm;
    mag.z *= invNorm;

    /* Trig functions */
    float sInc = SIN(AHRS_EKF_u.data[(8U * 1U) + 0U]);   /* AHRS_EKF_u(8,0) [8] */
    float cInc = COS(AHRS_EKF_u.data[(8U * 1U) + 0U]);   /* AHRS_EKF_u(8,0) [8] */
    float sPhi = SIN(AHRS_EKF_u.data[(0U * 1U) + 0U]);   /* AHRS_EKF_u(0,0) [0] */
    float cPhi = COS(AHRS_EKF_u.data[(0U * 1U) + 0U]);   /* AHRS_EKF_u(0,0) [0] */
    float sTheta = SIN(AHRS_EKF_u.data[(1U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1] */
    float cTheta = COS(AHRS_EKF_u.data[(1U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1] */
    float sPsi = SIN(AHRS_EKF_u.data[(2U * 1U) + 0U]);   /* AHRS_EKF_u(2,0) [2] */
    float cPsi = COS(AHRS_EKF_u.data[(2U * 1U) + 0U]);   /* AHRS_EKF_u(2,0) [2] */

    /* C matrix */
    //_C_mag.zeros(); //zeros or not?
    float tmp1 = (cPhi * sPsi) - (cPsi * sPhi * sTheta);
    _C_mag.data[(0U * AHRS_EKF_STATE_SIZE) + 1U] = (-sInc * cTheta) - (cInc * cPsi * sTheta);                                  /* _C_mag(0,1) [1] */
    _C_mag.data[(0U * AHRS_EKF_STATE_SIZE) + 2U] = -cInc * cTheta * sPsi;                                                      /* _C_mag(0,2) [2] */
    _C_mag.data[(0U * AHRS_EKF_STATE_SIZE) + 8U] = (-cInc * sTheta) - (cPsi * cTheta * sInc);                                  /* _C_mag(0,8) [8] */
    _C_mag.data[(1U * AHRS_EKF_STATE_SIZE) + 0U] = (cInc * ((sPhi * sPsi) + (cPhi * cPsi * sTheta))) + (cPhi * sInc * cTheta); /* _C_mag(1,0) [12] */
    _C_mag.data[(1U * AHRS_EKF_STATE_SIZE) + 1U] = (cInc * cPsi * cTheta * sPhi) - (sInc * sPhi * sTheta);                     /* _C_mag(1,1) [13] */
    _C_mag.data[(1U * AHRS_EKF_STATE_SIZE) + 2U] = -cInc * ((cPhi * cPsi) + (sPhi * sPsi * sTheta));                           /* _C_mag(1,2) [14] */
    _C_mag.data[(1U * AHRS_EKF_STATE_SIZE) + 8U] = (sInc * tmp1) + (cInc * cTheta * sPhi);                                     /* _C_mag(1,8) [20] */
    _C_mag.data[(2U * AHRS_EKF_STATE_SIZE) + 0U] = (cInc * tmp1) - (sInc * cTheta * sPhi);                                     /* _C_mag(2,0) [24] */
    _C_mag.data[(2U * AHRS_EKF_STATE_SIZE) + 1U] = (cInc * cPhi * cPsi * cTheta) - (cPhi * sInc * sTheta);                     /* _C_mag(2,1) [25] */
    _C_mag.data[(2U * AHRS_EKF_STATE_SIZE) + 2U] = cInc * ((cPsi * sPhi) - (cPhi * sPsi * sTheta));                            /* _C_mag(2,2) [26] */
    _C_mag.data[(2U * AHRS_EKF_STATE_SIZE) + 8U] = (cInc * cPhi * cTheta) - (sInc * ((sPhi * sPsi) + (cPhi * cPsi * sTheta))); /* _C_mag(2,8) [32] */

    deltaM.data[(0U * 1U) + 0U] = mag.x - ((cInc * cPsi * cTheta) - (sInc * sTheta));                                   /* deltaM(0,0) [0] */
    deltaM.data[(1U * 1U) + 0U] = mag.y - ((sInc * cTheta * sPhi) - (cInc * tmp1));                                     /* deltaM(1,0) [1] */
    deltaM.data[(2U * 1U) + 0U] = mag.z - ((cInc * ((sPhi * sPsi) + (cPhi * cPsi * sTheta))) + (cPhi * sInc * cTheta)); /* deltaM(2,0) [2] */

    /* Gain matrix K */
    //_M = QuadProd(_C, _P) + _R;
    QuadProd(&_C_mag, &_P, &M_mag);
    matrixAdd(&M_mag, &_R_mag, &M_mag);
    //_K = _P * (~_C) * (!_M);
    matrixMult_rhsT(&_P, &_C_mag, &TMP1_mag); //TMP1 contains _P * (~_C)
    //(void)matrixInversed_SPD(&M_mag, &TMP2_mag); //TMP2 contains (!_M)
    (void)matrixInversed_SPD3x3(&M_mag, &TMP2_mag); //TMP2 contains (!_M)

    /* Innovation gate on NIS = νᵀM⁻¹ν */
    float d0 = deltaM.data[(0U * 1U) + 0U]; /* deltaM(0,0) [0] */
    float d1 = deltaM.data[(1U * 1U) + 0U]; /* deltaM(1,0) [1] */
    float d2 = deltaM.data[(2U * 1U) + 0U]; /* deltaM(2,0) [2] */
    float nis = (d0
                 * ((TMP2_mag.data[(0U * 3U) + 0U] * d0) + (TMP2_mag.data[(0U * 3U) + 1U] * d1)
                    + (TMP2_mag.data[(0U * 3U) + 2U] * d2))) /* TMP2_mag(0,0) [0], TMP2_mag(0,1) [1], TMP2_mag(0,2) [2] */
                + (d1
                   * ((TMP2_mag.data[(1U * 3U) + 0U] * d0) + (TMP2_mag.data[(1U * 3U) + 1U] * d1)
                      + (TMP2_mag.data[(1U * 3U) + 2U] * d2))) /* TMP2_mag(1,0) [3], TMP2_mag(1,1) [4], TMP2_mag(1,2) [5] */
                + (d2
                   * ((TMP2_mag.data[(2U * 3U) + 0U] * d0) + (TMP2_mag.data[(2U * 3U) + 1U] * d1)
                      + (TMP2_mag.data[(2U * 3U) + 2U] * d2))); /* TMP2_mag(2,0) [6], TMP2_mag(2,1) [7], TMP2_mag(2,2) [8] */
    if (nis <= configAHRS_EKF_NIS_GATE_3DOF) {
        matrixMult(&TMP1_mag, &TMP2_mag, &K_mag);

        /* Correct state vector */
        //u += _K * deltaM
        matrixMult(&K_mag, &deltaM, &TMP3);
        matrixAdd(&AHRS_EKF_u, &TMP3, &AHRS_EKF_u);

        /* Updated P matrix */
        //_P -= _K * _C * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&K_mag, &_C_mag, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */                    //u(0,0) is roll according to IMU ref. frame
    angles->y = AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */                    //u(1,0) is pitch according to IMU ref. frame
    angles->z = fmodf(AHRS_EKF_u.data[(2U * 1U) + 0U], constTWOPI); /* AHRS_EKF_u(2,0) [2] */ //u(2,0) is yaw according to IMU ref. frame
    if (angles->z < 0.0f) {
        angles->z += constTWOPI;
    }

    /* Set velocities */
    velocities->x = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->y = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */ //u(4,0) is speed along local y axis according to IMU ref. frame
    velocities->z = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */ //u(5,0) is speed along local z axis according to IMU ref. frame

    (void)matrixDelete(&deltaM);
    (void)matrixDelete(&M_mag);
    (void)matrixDelete(&TMP1_mag);
    (void)matrixDelete(&TMP2_mag);
    (void)matrixDelete(&K_mag);
    return;
}

/*------------------------Update with velocity along x,y local-----------------------------*/
void AHRS_EKF_updateVelXY(axis3f_t* angles, axis3f_t* velocities, float vx, float vy, float dt_s) {
    matrix_t deltaM;
    matrix_t R_tmp;
    matrix_t C_tmp;

    (void)matrixInit(&deltaM, 2, 1);
    (void)matrixInit(&R_tmp, 2, 2);
    (void)matrixInit(&C_tmp, 2, AHRS_EKF_STATE_SIZE);

    /* R matrix */
    R_tmp.data[(0U * 2U) + 0U] = _r_vxy / dt_s;              /* R_tmp(0,0) [0] */
    R_tmp.data[(1U * 2U) + 1U] = R_tmp.data[(0U * 2U) + 0U]; /* R_tmp(1,1) [3], R_tmp(0,0) [0] */

    /* C matrix */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 3U] = 1.0f; /* C_tmp(0,3) [3] */
    C_tmp.data[(1U * AHRS_EKF_STATE_SIZE) + 4U] = 1.0f; /* C_tmp(1,4) [16] */

    /* Delta measures */
    deltaM.data[(0U * 1U) + 0U] = vx - AHRS_EKF_u.data[(3U * 1U) + 0U]; /* deltaM(0,0) [0], AHRS_EKF_u(3,0) [3] */
    deltaM.data[(1U * 1U) + 0U] = vy - AHRS_EKF_u.data[(4U * 1U) + 0U]; /* deltaM(1,0) [1], AHRS_EKF_u(4,0) [4] */

    /* Gain matrix K */
    //_M = QuadProd(C_tmp,_P) + R_tmp;
    QuadProd(&C_tmp, &_P, &_M);
    matrixAdd(&_M, &R_tmp, &_M);
    //_K = _P * (~C_tmp) * (!_M);
    matrixMult_rhsT(&_P, &C_tmp, &TMP1); //TMP1 contains _P * (~_C)
    //(void)matrixInversed_SPD(&_M, &TMP2); //TMP2 contains (!_M)
    (void)matrixInversed_SPD2x2(&_M, &TMP2); //TMP2 contains (!_M)

    /* Innovation gate on NIS = νᵀM⁻¹ν */
    float d0 = deltaM.data[(0U * 1U) + 0U]; /* deltaM(0,0) [0] */
    float d1 = deltaM.data[(1U * 1U) + 0U]; /* deltaM(1,0) [1] */
    float nis = (d0 * ((TMP2.data[(0U * 2U) + 0U] * d0) + (TMP2.data[(0U * 2U) + 1U] * d1)))
                + (d1 * ((TMP2.data[(1U * 2U) + 0U] * d0) + (TMP2.data[(1U * 2U) + 1U] * d1))); /* TMP2(0,0) [0], TMP2(0,1) [1], TMP2(1,0) [2], TMP2(1,1) [3] */
    if (nis <= configAHRS_EKF_NIS_GATE_2DOF) {
        matrixMult(&TMP1, &TMP2, &_K);

        /* Correct state vector */
        //u += _K * deltaM;
        matrixMult(&_K, &deltaM, &TMP3);
        matrixAdd(&AHRS_EKF_u, &TMP3, &AHRS_EKF_u);

        /* Updated P matrix */
        //_P -= _K * C_tmp * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&_K, &C_tmp, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */                    //u(0,0) is roll according to IMU ref. frame
    angles->y = AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */                    //u(1,0) is pitch according to IMU ref. frame
    angles->z = fmodf(AHRS_EKF_u.data[(2U * 1U) + 0U], constTWOPI); /* AHRS_EKF_u(2,0) [2] */ //u(2,0) is yaw according to IMU ref. frame
    if (angles->z < 0.0f) {
        angles->z += constTWOPI;
    }

    /* Set velocities */
    velocities->x = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->y = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */ //u(4,0) is speed along local y axis according to IMU ref. frame
    velocities->z = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */ //u(5,0) is speed along local z axis according to IMU ref. frame

    (void)matrixDelete(&deltaM);
    (void)matrixDelete(&R_tmp);
    (void)matrixDelete(&C_tmp);

    return;
}

/*-------------------------Update with velocity along z local-------------------------------*/
void AHRS_EKF_updateVelZ(axis3f_t* angles, axis3f_t* velocities, float vz, float dt_s) {
    matrix_t C_tmp;
    matrix_t K;

    (void)matrixInit(&C_tmp, 1, AHRS_EKF_STATE_SIZE);
    (void)matrixInit(&K, AHRS_EKF_STATE_SIZE, 1);

    /* C matrix */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 5U] = 1.0f; /* C_tmp(0,5) [5] */

    /* Delta measures */
    float deltaM = vz - AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */

    /* Gain matrix K (change K with _K in correction and update of P) */
    /*_M = QuadProd(C_tmp,_P) + (_r_vz / dt_s);
   _K = _P * (~C_tmp) * (!_M);*/

    /* Faster Gain matrix K */
    float inv_m = 1.0f / (_P.data[(5U * AHRS_EKF_STATE_SIZE) + 5U] + (_r_vz / dt_s)); /* _P(5,5) [65] */

    /* Innovation gate on NIS = νᵀM⁻¹ν */
    float nis = (deltaM * deltaM) * inv_m;
    if (nis <= configAHRS_EKF_NIS_GATE_1DOF) {
        for (uint8_t i = 0; i < _P.rows; i++) {
            K.data[(i * 1U) + 0U] = _P.data[(i * AHRS_EKF_STATE_SIZE) + 5U] * inv_m; /* K(i,0), _P(i,5) */
        }

        /* Correct state vector */
        //u += K * deltaM;
        matrixMultScalar(&K, deltaM, &TMP3);
        matrixAdd(&AHRS_EKF_u, &TMP3, &AHRS_EKF_u);

        /* Updated P matrix */
        //_P -= K * C_tmp * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&K, &C_tmp, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */                    //u(0,0) is roll according to IMU ref. frame
    angles->y = AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */                    //u(1,0) is pitch according to IMU ref. frame
    angles->z = fmodf(AHRS_EKF_u.data[(2U * 1U) + 0U], constTWOPI); /* AHRS_EKF_u(2,0) [2] */ //u(2,0) is yaw according to IMU ref. frame
    if (angles->z < 0.0f) {
        angles->z += constTWOPI;
    }

    /* Set velocities */
    velocities->x = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->y = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */ //u(4,0) is speed along local y axis according to IMU ref. frame
    velocities->z = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */ //u(5,0) is speed along local z axis according to IMU ref. frame

    (void)matrixDelete(&C_tmp);
    (void)matrixDelete(&K);

    return;
}

//-------------------------Update with velocity along N,E global------------------------------//
void AHRS_EKF_updateVelNE(axis3f_t* angles, axis3f_t* velocities, float vN, float vE, float dt_s) {
    matrix_t deltaM;
    matrix_t R_tmp;
    matrix_t C_tmp;

    (void)matrixInit(&deltaM, 2, 1);
    (void)matrixInit(&R_tmp, 2, 2);
    (void)matrixInit(&C_tmp, 2, AHRS_EKF_STATE_SIZE);

    /* R matrix */
    R_tmp.data[(0U * 2U) + 0U] = _r_vne / dt_s;              /* R_tmp(0,0) [0] */
    R_tmp.data[(1U * 2U) + 1U] = R_tmp.data[(0U * 2U) + 0U]; /* R_tmp(1,1) [3], R_tmp(0,0) [0] */

    /* Trig functions */
    float sPhi = SIN(AHRS_EKF_u.data[(0U * 1U) + 0U]);   /* AHRS_EKF_u(0,0) [0] */
    float cPhi = COS(AHRS_EKF_u.data[(0U * 1U) + 0U]);   /* AHRS_EKF_u(0,0) [0] */
    float sTheta = SIN(AHRS_EKF_u.data[(1U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1] */
    float cTheta = COS(AHRS_EKF_u.data[(1U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1] */
    float sPsi = SIN(AHRS_EKF_u.data[(2U * 1U) + 0U]);   /* AHRS_EKF_u(2,0) [2] */
    float cPsi = COS(AHRS_EKF_u.data[(2U * 1U) + 0U]);   /* AHRS_EKF_u(2,0) [2] */

    /* C matrix */
    //C_tmp.zeros(); //zeros or not?
    float tmp1 = (sPhi * sPsi) + (cPhi * cPsi * sTheta);
    float tmp2 = (cPhi * cPsi) + (sPhi * sPsi * sTheta);
    float tmp3 = (cPhi * sPsi) - (cPsi * sPhi * sTheta);
    float tmp4 = (cPsi * sPhi) - (cPhi * sPsi * sTheta);
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 0U] =
        (AHRS_EKF_u.data[(4U * 1U) + 0U] * tmp1) + (AHRS_EKF_u.data[(5U * 1U) + 0U] * tmp3); /* C_tmp(0,0) [0], AHRS_EKF_u(4,0) [4], AHRS_EKF_u(5,0) [5] */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 1U] =                                            /* C_tmp(0,1) [1] */
        (AHRS_EKF_u.data[(5U * 1U) + 0U] * cPhi * cPsi * cTheta) - (AHRS_EKF_u.data[(3U * 1U) + 0U] * cPsi * sTheta)
        + (AHRS_EKF_u.data[(4U * 1U) + 0U] * cPsi * cTheta * sPhi); /* AHRS_EKF_u(5,0) [5], AHRS_EKF_u(3,0) [3], AHRS_EKF_u(4,0) [4] */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 2U] =
        (AHRS_EKF_u.data[(5U * 1U) + 0U] * tmp4) - (AHRS_EKF_u.data[(4U * 1U) + 0U] * tmp2)
        - (AHRS_EKF_u.data[(3U * 1U) + 0U] * cTheta * sPsi);     /* C_tmp(0,2) [2], AHRS_EKF_u(5,0) [5], AHRS_EKF_u(4,0) [4], AHRS_EKF_u(3,0) [3] */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 3U] = cPsi * cTheta; /* C_tmp(0,3) [3] */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 4U] = -tmp3;         /* C_tmp(0,4) [4] */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 5U] = tmp1;          /* C_tmp(0,5) [5] */
    C_tmp.data[(1U * AHRS_EKF_STATE_SIZE) + 0U] =
        (-AHRS_EKF_u.data[(4U * 1U) + 0U] * tmp4) - (AHRS_EKF_u.data[(5U * 1U) + 0U] * tmp2); /* C_tmp(1,0) [12], AHRS_EKF_u(4,0) [4], AHRS_EKF_u(5,0) [5] */
    C_tmp.data[(1U * AHRS_EKF_STATE_SIZE) + 1U] =                                             /* C_tmp(1,1) [13] */
        (AHRS_EKF_u.data[(5U * 1U) + 0U] * cPhi * cTheta * sPsi) - (AHRS_EKF_u.data[(3U * 1U) + 0U] * sPsi * sTheta)
        + (AHRS_EKF_u.data[(4U * 1U) + 0U] * cTheta * sPhi * sPsi); /* AHRS_EKF_u(5,0) [5], AHRS_EKF_u(3,0) [3], AHRS_EKF_u(4,0) [4] */
    C_tmp.data[(1U * AHRS_EKF_STATE_SIZE) + 2U] =
        (AHRS_EKF_u.data[(5U * 1U) + 0U] * tmp1) - (AHRS_EKF_u.data[(4U * 1U) + 0U] * tmp3)
        + (AHRS_EKF_u.data[(3U * 1U) + 0U] * cPsi * cTheta);     /* C_tmp(1,2) [14], AHRS_EKF_u(5,0) [5], AHRS_EKF_u(4,0) [4], AHRS_EKF_u(3,0) [3] */
    C_tmp.data[(1U * AHRS_EKF_STATE_SIZE) + 3U] = cTheta * sPsi; /* C_tmp(1,3) [15] */
    C_tmp.data[(1U * AHRS_EKF_STATE_SIZE) + 4U] = tmp2;          /* C_tmp(1,4) [16] */
    C_tmp.data[(1U * AHRS_EKF_STATE_SIZE) + 5U] = -tmp4;         /* C_tmp(1,5) [17] */

    /* Delta measures */
    deltaM.data[(0U * 1U) + 0U] =
        vN
        - ((AHRS_EKF_u.data[(5U * 1U) + 0U] * tmp1) - (AHRS_EKF_u.data[(4U * 1U) + 0U] * tmp3)
           + (AHRS_EKF_u.data[(3U * 1U) + 0U] * cPsi * cTheta)); /* deltaM(0,0) [0], AHRS_EKF_u(5,0) [5], AHRS_EKF_u(4,0) [4], AHRS_EKF_u(3,0) [3] */
    deltaM.data[(1U * 1U) + 0U] =
        vE
        - ((AHRS_EKF_u.data[(4U * 1U) + 0U] * tmp2) - (AHRS_EKF_u.data[(5U * 1U) + 0U] * tmp4)
           + (AHRS_EKF_u.data[(3U * 1U) + 0U] * cTheta * sPsi)); /* deltaM(1,0) [1], AHRS_EKF_u(4,0) [4], AHRS_EKF_u(5,0) [5], AHRS_EKF_u(3,0) [3] */

    /* Gain matrix K */
    //_M = QuadProd(C_tmp,_P) + R_tmp;
    QuadProd(&C_tmp, &_P, &_M);
    matrixAdd(&_M, &R_tmp, &_M);
    //_K = _P * (~C_tmp) * (!_M);
    matrixMult_rhsT(&_P, &C_tmp, &TMP1); //TMP1 contains _P * (~_C)
    //(void)matrixInversed_SPD(&_M, &TMP2); //TMP2 contains (!_M)
    (void)matrixInversed_SPD2x2(&_M, &TMP2); //TMP2 contains (!_M)

    /* Innovation gate on NIS = νᵀM⁻¹ν */
    float d0 = deltaM.data[(0U * 1U) + 0U]; /* deltaM(0,0) [0] */
    float d1 = deltaM.data[(1U * 1U) + 0U]; /* deltaM(1,0) [1] */
    float nis = (d0 * ((TMP2.data[(0U * 2U) + 0U] * d0) + (TMP2.data[(0U * 2U) + 1U] * d1)))
                + (d1 * ((TMP2.data[(1U * 2U) + 0U] * d0) + (TMP2.data[(1U * 2U) + 1U] * d1))); /* TMP2(0,0) [0], TMP2(0,1) [1], TMP2(1,0) [2], TMP2(1,1) [3] */
    if (nis <= configAHRS_EKF_NIS_GATE_2DOF) {
        matrixMult(&TMP1, &TMP2, &_K);

        /* Correct state vector */
        //u += _K * deltaM;
        matrixMult(&_K, &deltaM, &TMP3);
        matrixAdd(&AHRS_EKF_u, &TMP3, &AHRS_EKF_u);

        /* Updated P matrix */
        //_P -= _K * C_tmp * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&_K, &C_tmp, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */                    //u(0,0) is roll according to IMU ref. frame
    angles->y = AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */                    //u(1,0) is pitch according to IMU ref. frame
    angles->z = fmodf(AHRS_EKF_u.data[(2U * 1U) + 0U], constTWOPI); /* AHRS_EKF_u(2,0) [2] */ //u(2,0) is yaw according to IMU ref. frame
    if (angles->z < 0.0f) {
        angles->z += constTWOPI;
    }

    /* Set velocities */
    velocities->x = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->y = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */ //u(4,0) is speed along local y axis according to IMU ref. frame
    velocities->z = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */ //u(5,0) is speed along local z axis according to IMU ref. frame

    (void)matrixDelete(&deltaM);
    (void)matrixDelete(&R_tmp);
    (void)matrixDelete(&C_tmp);

    return;
}

//--------------------------Update with velocity along D global--------------------------------//
void AHRS_EKF_updateVelD(axis3f_t* angles, axis3f_t* velocities, float vD, float dt_s) {
    matrix_t C_tmp;
    matrix_t K;
    matrix_t M;

    (void)matrixInit(&C_tmp, 1, AHRS_EKF_STATE_SIZE);
    (void)matrixInit(&K, AHRS_EKF_STATE_SIZE, 1);
    (void)matrixInit(&M, 1, 1);

    /* Trig functions */
    float sPhi = SIN(AHRS_EKF_u.data[(0U * 1U) + 0U]);   /* AHRS_EKF_u(0,0) [0] */
    float cPhi = COS(AHRS_EKF_u.data[(0U * 1U) + 0U]);   /* AHRS_EKF_u(0,0) [0] */
    float sTheta = SIN(AHRS_EKF_u.data[(1U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1] */
    float cTheta = COS(AHRS_EKF_u.data[(1U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1] */

    /* C matrix */
    //C_tmp.zeros(); //zeros or not?
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 0U] =
        (AHRS_EKF_u.data[(4U * 1U) + 0U] * cPhi * cTheta)
        - (AHRS_EKF_u.data[(5U * 1U) + 0U] * cTheta * sPhi); /* C_tmp(0,0) [0], AHRS_EKF_u(4,0) [4], AHRS_EKF_u(5,0) [5] */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 1U] =
        (-AHRS_EKF_u.data[(3U * 1U) + 0U] * cTheta) - (AHRS_EKF_u.data[(5U * 1U) + 0U] * cPhi * sTheta)
        - (AHRS_EKF_u.data[(4U * 1U) + 0U] * sPhi * sTheta);     /* C_tmp(0,1) [1], AHRS_EKF_u(3,0) [3], AHRS_EKF_u(5,0) [5], AHRS_EKF_u(4,0) [4] */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 3U] = -sTheta;       /* C_tmp(0,3) [3] */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 4U] = cTheta * sPhi; /* C_tmp(0,4) [4] */
    C_tmp.data[(0U * AHRS_EKF_STATE_SIZE) + 5U] = cPhi * cTheta; /* C_tmp(0,5) [5] */

    /* Delta measures */
    float deltaM = vD
                   - ((AHRS_EKF_u.data[(5U * 1U) + 0U] * cPhi * cTheta) - (AHRS_EKF_u.data[(3U * 1U) + 0U] * sTheta)
                      + (AHRS_EKF_u.data[(4U * 1U) + 0U] * cTheta * sPhi)); /* AHRS_EKF_u(5,0) [5], AHRS_EKF_u(3,0) [3], AHRS_EKF_u(4,0) [4] */

    /* Gain matrix K */
    //_M = QuadProd(C_tmp,_P) + (_r_vd / dt_s);
    QuadProd(&C_tmp, &_P, &M);
    M.data[(0U * 1U) + 0U] += (_r_vd / dt_s); /* M(0,0) [0] */
    //K = _P * (~C_tmp) * (!_M);

    /* Innovation gate on NIS = νᵀM⁻¹ν */
    float nis = (deltaM * deltaM) / M.data[(0U * 1U) + 0U]; /* M(0,0) [0] */
    if (nis <= configAHRS_EKF_NIS_GATE_1DOF) {
        matrixMult_rhsT(&_P, &C_tmp, &K);
        matrixMultScalar(&K, 1.0f / M.data[(0U * 1U) + 0U], &K); /* M(0,0) [0] */

        /* Correct state vector */
        //u += K * deltaM;
        matrixMultScalar(&K, deltaM, &TMP3);
        matrixAdd(&AHRS_EKF_u, &TMP3, &AHRS_EKF_u);

        /* Updated P matrix */
        //_P -= _K * C_tmp * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&K, &C_tmp, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */                    //u(0,0) is roll according to IMU ref. frame
    angles->y = AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */                    //u(1,0) is pitch according to IMU ref. frame
    angles->z = fmodf(AHRS_EKF_u.data[(2U * 1U) + 0U], constTWOPI); /* AHRS_EKF_u(2,0) [2] */ //u(2,0) is yaw according to IMU ref. frame
    if (angles->z < 0.0f) {
        angles->z += constTWOPI;
    }

    /* Set velocities */
    velocities->x = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->y = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */ //u(4,0) is speed along local y axis according to IMU ref. frame
    velocities->z = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */ //u(5,0) is speed along local z axis according to IMU ref. frame

    (void)matrixDelete(&C_tmp);
    (void)matrixDelete(&K);
    (void)matrixDelete(&M);

    return;
}

//-----------------------------------Starting values-----------------------------------------//
void AHRS_EKF_reset(axis3f_t* angles, axis3f_t* velocities, float phi0, float theta0, float psi0) {
    AHRS_EKF_u.data[(0U * 1U) + 0U] = phi0;                   /* AHRS_EKF_u(0,0) [0] */
    AHRS_EKF_u.data[(1U * 1U) + 0U] = theta0;                 /* AHRS_EKF_u(1,0) [1] */
    AHRS_EKF_u.data[(2U * 1U) + 0U] = psi0;                   /* AHRS_EKF_u(2,0) [2] */
    AHRS_EKF_u.data[(3U * 1U) + 0U] = 0.0f;                   /* AHRS_EKF_u(3,0) [3] */
    AHRS_EKF_u.data[(4U * 1U) + 0U] = 0.0f;                   /* AHRS_EKF_u(4,0) [4] */
    AHRS_EKF_u.data[(5U * 1U) + 0U] = 0.0f;                   /* AHRS_EKF_u(5,0) [5] */
    AHRS_EKF_u.data[(6U * 1U) + 0U] = configAHRS_EKF_C_DAMP0; /* AHRS_EKF_u(6,0) [6] */
    AHRS_EKF_u.data[(7U * 1U) + 0U] = 0.0f;                   /* AHRS_EKF_u(7,0) [7] */
    AHRS_EKF_u.data[(8U * 1U) + 0U] = configAHRS_EKF_INCL0;   /* AHRS_EKF_u(8,0) [8] */
    AHRS_EKF_u.data[(9U * 1U) + 0U] = 0.0f;                   /* AHRS_EKF_u(9,0) [9] */
    AHRS_EKF_u.data[(10U * 1U) + 0U] = 0.0f;                  /* AHRS_EKF_u(10,0) [10] */
    AHRS_EKF_u.data[(11U * 1U) + 0U] = 0.0f;                  /* AHRS_EKF_u(11,0) [11] */

    /* Reset covariance matrix */
    AHRS_EKF_seedCovariance();

    /* Set angles */
    angles->x = AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */                    //u(0,0) is roll according to IMU ref. frame
    angles->y = AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */                    //u(1,0) is pitch according to IMU ref. frame
    angles->z = fmodf(AHRS_EKF_u.data[(2U * 1U) + 0U], constTWOPI); /* AHRS_EKF_u(2,0) [2] */ //u(2,0) is yaw according to IMU ref. frame
    if (angles->z < 0.0f) {
        angles->z += constTWOPI;
    }

    /* Set velocities */
    velocities->x = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->y = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */ //u(4,0) is speed along local y axis according to IMU ref. frame
    velocities->z = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */ //u(5,0) is speed along local z axis according to IMU ref. frame

    return;
}

//-------------------------------------Input noises------------------------------------------//
void AHRS_EKF_setInputNoises(float gxy, float gz, float az, float c_damp, float b_az, float incl, float b_g) {
    _W.data[(0U * 10U) + 0U] = gxy * configAHRS_EKF_LOOP_TIME_S;    /* _W(0,0) [0] */
    _W.data[(1U * 10U) + 1U] = gxy * configAHRS_EKF_LOOP_TIME_S;    /* _W(1,1) [11] */
    _W.data[(2U * 10U) + 2U] = gz * configAHRS_EKF_LOOP_TIME_S;     /* _W(2,2) [22] */
    _W.data[(3U * 10U) + 3U] = az * configAHRS_EKF_LOOP_TIME_S;     /* _W(3,3) [33] */
    _W.data[(4U * 10U) + 4U] = c_damp * configAHRS_EKF_LOOP_TIME_S; /* _W(4,4) [44] */
    _W.data[(5U * 10U) + 5U] = b_az * configAHRS_EKF_LOOP_TIME_S;   /* _W(5,5) [55] */
    _W.data[(6U * 10U) + 6U] = incl * configAHRS_EKF_LOOP_TIME_S;   /* _W(6,6) [66] */
    _W.data[(7U * 10U) + 7U] = b_g * configAHRS_EKF_LOOP_TIME_S;    /* _W(7,7) [77] */
    _W.data[(8U * 10U) + 8U] = b_g * configAHRS_EKF_LOOP_TIME_S;    /* _W(8,8) [88] */
    _W.data[(9U * 10U) + 9U] = b_g * configAHRS_EKF_LOOP_TIME_S;    /* _W(9,9) [99] */

    return;
}

//----------------------------------Output accel noises--------------------------------------//
void AHRS_EKF_setAccelNoise(float axy) {
    float inv_loop_time_pred_update_acc_s = 1.0f / configAHRS_EKF_LOOP_TIME_S;
    _R_acc.data[(0U * 2U) + 0U] = axy * inv_loop_time_pred_update_acc_s; /* _R_acc(0,0) [0] */
    _R_acc.data[(1U * 2U) + 1U] = axy * inv_loop_time_pred_update_acc_s; /* _R_acc(1,1) [3] */
    return;
}

//-----------------------------------Output mag noises---------------------------------------//
void AHRS_EKF_setMagNoise(float m) {
    float inv_loop_time_mag_s = 1.0f / configAHRS_EKF_MAG_UPDATE_TIME_S;
    _R_mag.data[(0U * 3U) + 0U] = m * inv_loop_time_mag_s; /* _R_mag(0,0) [0] */
    _R_mag.data[(1U * 3U) + 1U] = m * inv_loop_time_mag_s; /* _R_mag(1,1) [4] */
    _R_mag.data[(2U * 3U) + 2U] = m * inv_loop_time_mag_s; /* _R_mag(2,2) [8] */
    return;
}

/*------------------------Output velocity noises along x,y local----------------------------*/
void AHRS_EKF_setVelXYNoise(float vxy) {
    _r_vxy = vxy;

    return;
}

/*-------------------------Output velocity noises along z local-----------------------------*/
void AHRS_EKF_setVelZNoise(float vz) {
    _r_vz = vz;

    return;
}

/*------------------------Output velocity noises along N,E global---------------------------*/
void AHRS_EKF_setVelNENoise(float vNE) {
    _r_vne = vNE;

    return;
}

/*------------------------Output velocity noises along D global-----------------------------*/
void AHRS_EKF_setVelDNoise(float vD) {
    _r_vd = vD;

    return;
}

/*----------------------------Get values from state vector----------------------------------*/
float AHRS_EKF_getStateValue(uint8_t idx) {
    if (idx >= (uint8_t)AHRS_EKF_STATE_SIZE) {
        return 0.0f;
    }

    return AHRS_EKF_u.data[(idx * 1U) + 0U]; /* AHRS_EKF_u(idx,0) */
}
