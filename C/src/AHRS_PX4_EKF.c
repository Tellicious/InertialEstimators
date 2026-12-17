/* BEGIN Header */
/**
 ******************************************************************************
 * \file            AHRS_PX4_EKF.c
 * \author          Andrea Vivani
 * \brief           PX4 attitude and heading EKF estimator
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

#include "AHRS_PX4_EKF.h"
#include "basicMath.h"
#include "matrix.h"
#include "numMethods.h"

/* Private variables ---------------------------------------------------------*/

static matrix_t
    AHRS_EKF_u; //(Roll=Phi, Pitch=Theta, Yaw=Psi, Xd, Yd, Zd, c_damp, b_az, incl, bconstGx, bconstGy, bconstGz) angles in rad, angular velocities in rad/s, velocities in m/s, c_damp in N*s/m
static matrix_t _A; //state matrix
static matrix_t _C; // output matrix
static matrix_t _J;
static matrix_t _Ji;
static matrix_t _Q;
static matrix_t _P;      //expected errors value matrix
static matrix_t _R_acc;  //accelerometer noises covariance matrix
static matrix_t _R_gyro; //gyroscope noises covariance matrix
static matrix_t _R_mag;  //magnetometer noises covariance matrix
static matrix_t _M;      //temporary matrix
static matrix_t _K;      //gain matrix

/* Support and temporary variables */
static matrix_t TMP1;
static matrix_t TMP2;
static matrix_t TMP3;
static matrix_t TMP4;
static matrix_t TMP5;

/* Functions -----------------------------------------------------------------*/
void AHRS_PX4_EKF_init(void) {

    /* Initialize matrices */
    matrixInit(&AHRS_EKF_u, 12, 1);
    matrixInit(&_A, 12, 12);
    matrixInit(&_C, 3, 12);
    matrixInit(&_J, 3, 3);
    matrixInit(&_Ji, 3, 3);
    matrixInit(&_Q, 12, 12);
    matrixInit(&_P, 12, 12);
    matrixInit(&_R_acc, 3, 3);
    matrixInit(&_R_gyro, 3, 3);
    matrixInit(&_R_mag, 3, 3);
    matrixInit(&_M, 3, 3);
    matrixInit(&_K, 12, 3);
    matrixInit(&TMP1, 12, 3);
    matrixInit(&TMP2, 3, 3);
    matrixInit(&TMP3, 12, 1);
    matrixInit(&TMP4, 12, 12);
    matrixInit(&TMP5, 12, 12);

    matrixIdentity(&_P);
    matrixMultScalar(&_P, 200, &_P);
    matrixIdentity(&_J);
    //matrixInversed(&_J, &_Ji);
    (void)matrixInversed_SPD3x3(&_J, &_Ji); /* inertia matrix: symmetric positive definite */

    AHRS_EKF_u.data[(8U * 1U) + 0U] = -constG;                                                          /* AHRS_EKF_u(8,0) [8] */
    AHRS_EKF_u.data[(9U * 1U) + 0U] = COS(configAHRS_PX4_EKF_INCL0);                                    /* AHRS_EKF_u(9,0) [9] */
    AHRS_EKF_u.data[(11U * 1U) + 0U] = SIN(configAHRS_PX4_EKF_INCL0);                                   /* AHRS_EKF_u(11,0) [11] */
    _Q.data[(0U * 12U) + 0U] = configAHRS_PX4_EKF_R_S_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;      /* _Q(0,0) [0] */
    _Q.data[(1U * 12U) + 1U] = configAHRS_PX4_EKF_R_S_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;      /* _Q(1,1) [13] */
    _Q.data[(2U * 12U) + 2U] = configAHRS_PX4_EKF_R_S_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;      /* _Q(2,2) [26] */
    _Q.data[(3U * 12U) + 3U] = configAHRS_PX4_EKF_R_A_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;      /* _Q(3,3) [39] */
    _Q.data[(4U * 12U) + 4U] = configAHRS_PX4_EKF_R_A_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;      /* _Q(4,4) [52] */
    _Q.data[(5U * 12U) + 5U] = configAHRS_PX4_EKF_R_A_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;      /* _Q(5,5) [65] */
    _Q.data[(6U * 12U) + 6U] = configAHRS_PX4_EKF_A_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;        /* _Q(6,6) [78] */
    _Q.data[(7U * 12U) + 7U] = configAHRS_PX4_EKF_A_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;        /* _Q(7,7) [91] */
    _Q.data[(8U * 12U) + 8U] = configAHRS_PX4_EKF_A_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;        /* _Q(8,8) [104] */
    _Q.data[(9U * 12U) + 9U] = configAHRS_PX4_EKF_M_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;        /* _Q(9,9) [117] */
    _Q.data[(10U * 12U) + 10U] = configAHRS_PX4_EKF_M_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;      /* _Q(10,10) [130] */
    _Q.data[(11U * 12U) + 11U] = configAHRS_PX4_EKF_M_NOISE * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;      /* _Q(11,11) [143] */
    _R_gyro.data[(0U * 3U) + 0U] = configAHRS_PX4_EKF_GYRO_NOISE / configAHRS_PX4_EKF_GYRO_LOOP_TIME_S; /* _R_gyro(0,0) [0] */
    _R_gyro.data[(1U * 3U) + 1U] = configAHRS_PX4_EKF_GYRO_NOISE / configAHRS_PX4_EKF_GYRO_LOOP_TIME_S; /* _R_gyro(1,1) [4] */
    _R_gyro.data[(2U * 3U) + 2U] = configAHRS_PX4_EKF_GYRO_NOISE / configAHRS_PX4_EKF_GYRO_LOOP_TIME_S; /* _R_gyro(2,2) [8] */
    _R_acc.data[(0U * 3U) + 0U] = configAHRS_PX4_EKF_ACCEL_NOISE / configAHRS_PX4_EKF_ACC_LOOP_TIME_S;  /* _R_acc(0,0) [0] */
    _R_acc.data[(1U * 3U) + 1U] = configAHRS_PX4_EKF_ACCEL_NOISE / configAHRS_PX4_EKF_ACC_LOOP_TIME_S;  /* _R_acc(1,1) [4] */
    _R_acc.data[(2U * 3U) + 2U] = configAHRS_PX4_EKF_ACCEL_NOISE / configAHRS_PX4_EKF_ACC_LOOP_TIME_S;  /* _R_acc(2,2) [8] */
    _R_mag.data[(0U * 3U) + 0U] = configAHRS_PX4_EKF_MAG_NOISE / configAHRS_PX4_EKF_MAG_LOOP_TIME_S;    /* _R_mag(0,0) [0] */
    _R_mag.data[(1U * 3U) + 1U] = configAHRS_PX4_EKF_MAG_NOISE / configAHRS_PX4_EKF_MAG_LOOP_TIME_S;    /* _R_mag(1,1) [4] */
    _R_mag.data[(2U * 3U) + 2U] = configAHRS_PX4_EKF_MAG_NOISE / configAHRS_PX4_EKF_MAG_LOOP_TIME_S;    /* _R_mag(2,2) [8] */

    return;
}

void AHRS_PX4_EKF_prediction(void) {
    /*
     wx=  u(0);   % x  body angular rate
     wy=  u(1);   % y  body angular rate
     wz=  u(2);   % z  body angular rate
     
     wax=  u(3);  % x  body angular acceleration
     way=  u(4);  % y  body angular acceleration
     waz=  u(5);  % z  body angular acceleration
     
     zex=  u(6);  % x  component gravity vector
     zey=  u(7);  % y  component gravity vector
     zez=  u(8);  % z  component gravity vector
     
     mux=  u(9); % x  component magnetic field vector
     muy=  u(10); % y  component magnetic field vector
     muz=  u(11); % z  component magnetic field vector */

    float w1 = configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(0U * 1U) + 0U]; /* AHRS_EKF_u(0,0) [0] */
    float w2 = configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(1U * 1U) + 0U]; /* AHRS_EKF_u(1,0) [1] */
    float w3 = configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(2U * 1U) + 0U]; /* AHRS_EKF_u(2,0) [2] */
    /* A matrix */
    _A.data[(0U * 12U) + 0U] = 1.0f;                                                                     /* _A(0,0) [0] */
    _A.data[(0U * 12U) + 3U] = configAHRS_PX4_EKF_PRED_LOOP_TIME_S;                                      /* _A(0,3) [3] */
    _A.data[(1U * 12U) + 1U] = 1.0f;                                                                     /* _A(1,1) [13] */
    _A.data[(1U * 12U) + 4U] = configAHRS_PX4_EKF_PRED_LOOP_TIME_S;                                      /* _A(1,4) [16] */
    _A.data[(2U * 12U) + 2U] = 1.0f;                                                                     /* _A(2,2) [26] */
    _A.data[(2U * 12U) + 5U] = configAHRS_PX4_EKF_PRED_LOOP_TIME_S;                                      /* _A(2,5) [29] */
    _A.data[(3U * 12U) + 3U] = 1.0f;                                                                     /* _A(3,3) [39] */
    _A.data[(4U * 12U) + 4U] = 1.0f;                                                                     /* _A(4,4) [52] */
    _A.data[(5U * 12U) + 5U] = 1.0f;                                                                     /* _A(5,5) [65] */
    _A.data[(6U * 12U) + 1U] = -configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(8U * 1U) + 0U];   /* _A(6,1) [73], AHRS_EKF_u(8,0) [8] */
    _A.data[(6U * 12U) + 2U] = configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(7U * 1U) + 0U];    /* _A(6,2) [74], AHRS_EKF_u(7,0) [7] */
    _A.data[(6U * 12U) + 6U] = 1.0f;                                                                     /* _A(6,6) [78] */
    _A.data[(6U * 12U) + 7U] = w3;                                                                       /* _A(6,7) [79] */
    _A.data[(6U * 12U) + 8U] = -w2;                                                                      /* _A(6,8) [80] */
    _A.data[(7U * 12U) + 0U] = configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(8U * 1U) + 0U];    /* _A(7,0) [84], AHRS_EKF_u(8,0) [8] */
    _A.data[(7U * 12U) + 2U] = -configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(6U * 1U) + 0U];   /* _A(7,2) [86], AHRS_EKF_u(6,0) [6] */
    _A.data[(7U * 12U) + 6U] = -w3;                                                                      /* _A(7,6) [90] */
    _A.data[(7U * 12U) + 7U] = 1.0f;                                                                     /* _A(7,7) [91] */
    _A.data[(7U * 12U) + 8U] = w1;                                                                       /* _A(7,8) [92] */
    _A.data[(8U * 12U) + 0U] = -configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(7U * 1U) + 0U];   /* _A(8,0) [96], AHRS_EKF_u(7,0) [7] */
    _A.data[(8U * 12U) + 1U] = configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(6U * 1U) + 0U];    /* _A(8,1) [97], AHRS_EKF_u(6,0) [6] */
    _A.data[(8U * 12U) + 6U] = w2;                                                                       /* _A(8,6) [102] */
    _A.data[(8U * 12U) + 7U] = -w1;                                                                      /* _A(8,7) [103] */
    _A.data[(8U * 12U) + 8U] = 1.0f;                                                                     /* _A(8,8) [104] */
    _A.data[(9U * 12U) + 1U] = -configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(11U * 1U) + 0U];  /* _A(9,1) [109], AHRS_EKF_u(11,0) [11] */
    _A.data[(9U * 12U) + 2U] = configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(10U * 1U) + 0U];   /* _A(9,2) [110], AHRS_EKF_u(10,0) [10] */
    _A.data[(9U * 12U) + 9U] = 1.0f;                                                                     /* _A(9,9) [117] */
    _A.data[(9U * 12U) + 10U] = w3;                                                                      /* _A(9,10) [118] */
    _A.data[(9U * 12U) + 11U] = -w2;                                                                     /* _A(9,11) [119] */
    _A.data[(10U * 12U) + 0U] = configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(11U * 1U) + 0U];  /* _A(10,0) [120], AHRS_EKF_u(11,0) [11] */
    _A.data[(10U * 12U) + 2U] = -configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(9U * 1U) + 0U];  /* _A(10,2) [122], AHRS_EKF_u(9,0) [9] */
    _A.data[(10U * 12U) + 9U] = -w3;                                                                     /* _A(10,9) [129] */
    _A.data[(10U * 12U) + 10U] = 1.0f;                                                                   /* _A(10,10) [130] */
    _A.data[(10U * 12U) + 11U] = w1;                                                                     /* _A(10,11) [131] */
    _A.data[(11U * 12U) + 0U] = -configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(10U * 1U) + 0U]; /* _A(11,0) [132], AHRS_EKF_u(10,0) [10] */
    _A.data[(11U * 12U) + 1U] = configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(9U * 1U) + 0U];   /* _A(11,1) [133], AHRS_EKF_u(9,0) [9] */
    _A.data[(11U * 12U) + 9U] = w2;                                                                      /* _A(11,9) [141] */
    _A.data[(11U * 12U) + 10U] = -w1;                                                                    /* _A(11,10) [142] */
    _A.data[(11U * 12U) + 11U] = 1.0f;                                                                   /* _A(11,11) [143] */

    /* Predicted P matrix */
    QuadProd(&_A, &_P, &TMP4);
    matrixCopy(&TMP4, &_P);
    matrixAdd(&_Q, &_P, &_P);

    /* Compute the apriori state estimate from the previous aposteriori estimate */

    /* Body angular rates prediction */
#if (configAHRS_PX4_EKF_INERTIA_MATRIX == configAHRS_PX4_EKF_USE_COMPLETE_INERTIA_MATRIX)

    float t1 =
        _J.data[(0U * 3U) + 1U] * AHRS_EKF_u.data[(3U * 1U) + 0U] + _J.data[(1U * 3U) + 1U] * AHRS_EKF_u.data[(4U * 1U) + 0U]
        + _J.data[(1U * 3U) + 2U]
              * AHRS_EKF_u.data[(5U * 1U) + 0U]; /* _J(0,1) [1], AHRS_EKF_u(3,0) [3], _J(1,1) [4], AHRS_EKF_u(4,0) [4], _J(1,2) [5], AHRS_EKF_u(5,0) [5] */
    float t2 =
        _J.data[(0U * 3U) + 0U] * AHRS_EKF_u.data[(3U * 1U) + 0U] + _J.data[(0U * 3U) + 1U] * AHRS_EKF_u.data[(4U * 1U) + 0U]
        + _J.data[(0U * 3U) + 2U]
              * AHRS_EKF_u.data[(5U * 1U) + 0U]; /* _J(0,0) [0], AHRS_EKF_u(3,0) [3], _J(0,1) [1], AHRS_EKF_u(4,0) [4], _J(0,2) [2], AHRS_EKF_u(5,0) [5] */
    float t3 =
        _J.data[(0U * 3U) + 2U] * AHRS_EKF_u.data[(3U * 1U) + 0U] + _J.data[(1U * 3U) + 2U] * AHRS_EKF_u.data[(4U * 1U) + 0U]
        + _J.data[(2U * 3U) + 2U]
              * AHRS_EKF_u.data[(5U * 1U) + 0U]; /* _J(0,2) [2], AHRS_EKF_u(3,0) [3], _J(1,2) [5], AHRS_EKF_u(4,0) [4], _J(2,2) [8], AHRS_EKF_u(5,0) [5] */
    float tmp1 = AHRS_EKF_u.data[(3U * 1U) + 0U] * t1 - AHRS_EKF_u.data[(4U * 1U) + 0U] * t2; /* AHRS_EKF_u(3,0) [3], AHRS_EKF_u(4,0) [4] */
    float tmp2 = AHRS_EKF_u.data[(3U * 1U) + 0U] * t3 - AHRS_EKF_u.data[(5U * 1U) + 0U] * t2; /* AHRS_EKF_u(3,0) [3], AHRS_EKF_u(5,0) [5] */
    float tmp3 = AHRS_EKF_u.data[(4U * 1U) + 0U] * t3 - AHRS_EKF_u.data[(5U * 1U) + 0U] * t1; /* AHRS_EKF_u(4,0) [4], AHRS_EKF_u(5,0) [5] */

    float wax = AHRS_EKF_u.data[(3U * 1U) + 0U]
                - configAHRS_PX4_EKF_PRED_LOOP_TIME_S
                      * (_Ji.data[(0U * 3U) + 2U] * tmp1 - _Ji.data[(0U * 3U) + 1U] * tmp2
                         + _Ji.data[(0U * 3U) + 0U] * tmp3); /* AHRS_EKF_u(3,0) [3], _Ji(0,2) [2], _Ji(0,1) [1], _Ji(0,0) [0] */
    float way = AHRS_EKF_u.data[(4U * 1U) + 0U]
                - configAHRS_PX4_EKF_PRED_LOOP_TIME_S
                      * (_Ji.data[(1U * 3U) + 2U] * tmp1 - _Ji.data[(1U * 3U) + 1U] * tmp2
                         + _Ji.data[(0U * 3U) + 1U] * tmp3); /* AHRS_EKF_u(4,0) [4], _Ji(1,2) [5], _Ji(1,1) [4], _Ji(0,1) [1] */
    float waz = AHRS_EKF_u.data[(5U * 1U) + 0U]
                - configAHRS_PX4_EKF_PRED_LOOP_TIME_S
                      * (_Ji.data[(2U * 3U) + 2U] * tmp1 - _Ji.data[(1U * 3U) + 2U] * tmp2
                         + _Ji.data[(0U * 3U) + 2U] * tmp3); /* AHRS_EKF_u(5,0) [5], _Ji(2,2) [8], _Ji(1,2) [5], _Ji(0,2) [2] */

#elif (configAHRS_PX4_EKF_INERTIA_MATRIX == configAHRS_PX4_EKF_USE_DIAGONAL_INERTIA_MATRIX)

    float wax = AHRS_EKF_u.data[(3U * 1U) + 0U] /* AHRS_EKF_u(3,0) [3] */
                + (configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(4U * 1U) + 0U] * AHRS_EKF_u.data[(5U * 1U) + 0U]
                   * (_J.data[(1U * 3U) + 1U] - _J.data[(2U * 3U) + 2U]))
                      / _J.data[(0U * 3U) + 0U]; /* AHRS_EKF_u(4,0) [4], AHRS_EKF_u(5,0) [5], _J(1,1) [4], _J(2,2) [8], _J(0,0) [0] */
    float way = AHRS_EKF_u.data[(4U * 1U) + 0U]  /* AHRS_EKF_u(4,0) [4] */
                - (configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(3U * 1U) + 0U] * AHRS_EKF_u.data[(5U * 1U) + 0U]
                   * (_J.data[(0U * 3U) + 0U] - _J.data[(2U * 3U) + 2U]))
                      / _J.data[(1U * 3U) + 1U]; /* AHRS_EKF_u(3,0) [3], AHRS_EKF_u(5,0) [5], _J(0,0) [0], _J(2,2) [8], _J(1,1) [4] */
    float waz = AHRS_EKF_u.data[(5U * 1U) + 0U]  /* AHRS_EKF_u(5,0) [5] */
                + (configAHRS_PX4_EKF_PRED_LOOP_TIME_S * AHRS_EKF_u.data[(3U * 1U) + 0U] * AHRS_EKF_u.data[(4U * 1U) + 0U]
                   * (_J.data[(0U * 3U) + 0U] - _J.data[(1U * 3U) + 1U]))
                      / _J.data[(2U * 3U) + 2U]; /* AHRS_EKF_u(3,0) [3], AHRS_EKF_u(4,0) [4], _J(0,0) [0], _J(1,1) [4], _J(2,2) [8] */

#else

    float wax = AHRS_EKF_u.data[(3U * 1U) + 0U]; /* AHRS_EKF_u(3,0) [3] */
    float way = AHRS_EKF_u.data[(4U * 1U) + 0U]; /* AHRS_EKF_u(4,0) [4] */
    float waz = AHRS_EKF_u.data[(5U * 1U) + 0U]; /* AHRS_EKF_u(5,0) [5] */

#endif

    float delta_u6 = configAHRS_PX4_EKF_PRED_LOOP_TIME_S
                     * (AHRS_EKF_u.data[(2U * 1U) + 0U] * AHRS_EKF_u.data[(7U * 1U) + 0U]
                        - AHRS_EKF_u.data[(1U * 1U) + 0U]
                              * AHRS_EKF_u.data[(8U * 1U) + 0U]); /* AHRS_EKF_u(2,0) [2], AHRS_EKF_u(7,0) [7], AHRS_EKF_u(1,0) [1], AHRS_EKF_u(8,0) [8] */

    float delta_u7 = configAHRS_PX4_EKF_PRED_LOOP_TIME_S
                     * (AHRS_EKF_u.data[(0U * 1U) + 0U] * AHRS_EKF_u.data[(8U * 1U) + 0U]
                        - AHRS_EKF_u.data[(2U * 1U) + 0U]
                              * AHRS_EKF_u.data[(6U * 1U) + 0U]); /* AHRS_EKF_u(0,0) [0], AHRS_EKF_u(8,0) [8], AHRS_EKF_u(2,0) [2], AHRS_EKF_u(6,0) [6] */
    float delta_u8 = configAHRS_PX4_EKF_PRED_LOOP_TIME_S
                     * (AHRS_EKF_u.data[(1U * 1U) + 0U] * AHRS_EKF_u.data[(6U * 1U) + 0U]
                        - AHRS_EKF_u.data[(0U * 1U) + 0U]
                              * AHRS_EKF_u.data[(7U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1], AHRS_EKF_u(6,0) [6], AHRS_EKF_u(0,0) [0], AHRS_EKF_u(7,0) [7] */

    float delta_u9 = configAHRS_PX4_EKF_PRED_LOOP_TIME_S
                     * (AHRS_EKF_u.data[(2U * 1U) + 0U] * AHRS_EKF_u.data[(10U * 1U) + 0U]
                        - AHRS_EKF_u.data[(1U * 1U) + 0U]
                              * AHRS_EKF_u.data[(11U * 1U) + 0U]); /* AHRS_EKF_u(2,0) [2], AHRS_EKF_u(10,0) [10], AHRS_EKF_u(1,0) [1], AHRS_EKF_u(11,0) [11] */
    float delta_u10 = configAHRS_PX4_EKF_PRED_LOOP_TIME_S
                      * (AHRS_EKF_u.data[(0U * 1U) + 0U] * AHRS_EKF_u.data[(11U * 1U) + 0U]
                         - AHRS_EKF_u.data[(2U * 1U) + 0U]
                               * AHRS_EKF_u.data[(9U * 1U) + 0U]); /* AHRS_EKF_u(0,0) [0], AHRS_EKF_u(11,0) [11], AHRS_EKF_u(2,0) [2], AHRS_EKF_u(9,0) [9] */
    float delta_u11 = configAHRS_PX4_EKF_PRED_LOOP_TIME_S
                      * (AHRS_EKF_u.data[(1U * 1U) + 0U] * AHRS_EKF_u.data[(9U * 1U) + 0U]
                         - AHRS_EKF_u.data[(0U * 1U) + 0U]
                               * AHRS_EKF_u.data[(10U * 1U) + 0U]); /* AHRS_EKF_u(1,0) [1], AHRS_EKF_u(9,0) [9], AHRS_EKF_u(0,0) [0], AHRS_EKF_u(10,0) [10] */

    /* Predict state */
    AHRS_EKF_u.data[(0U * 1U) + 0U] += configAHRS_PX4_EKF_PRED_LOOP_TIME_S * wax; /* AHRS_EKF_u(0,0) [0] */
    AHRS_EKF_u.data[(1U * 1U) + 0U] += configAHRS_PX4_EKF_PRED_LOOP_TIME_S * way; /* AHRS_EKF_u(1,0) [1] */
    AHRS_EKF_u.data[(2U * 1U) + 0U] += configAHRS_PX4_EKF_PRED_LOOP_TIME_S * waz; /* AHRS_EKF_u(2,0) [2] */
    AHRS_EKF_u.data[(3U * 1U) + 0U] = wax;                                        /* AHRS_EKF_u(3,0) [3] */
    AHRS_EKF_u.data[(4U * 1U) + 0U] = way;                                        /* AHRS_EKF_u(4,0) [4] */
    AHRS_EKF_u.data[(5U * 1U) + 0U] = waz;                                        /* AHRS_EKF_u(5,0) [5] */
    AHRS_EKF_u.data[(6U * 1U) + 0U] += delta_u6;                                  /* AHRS_EKF_u(6,0) [6] */
    AHRS_EKF_u.data[(7U * 1U) + 0U] += delta_u7;                                  /* AHRS_EKF_u(7,0) [7] */
    AHRS_EKF_u.data[(8U * 1U) + 0U] += delta_u8;                                  /* AHRS_EKF_u(8,0) [8] */
    AHRS_EKF_u.data[(9U * 1U) + 0U] += delta_u9;                                  /* AHRS_EKF_u(9,0) [9] */
    AHRS_EKF_u.data[(10U * 1U) + 0U] += delta_u10;                                /* AHRS_EKF_u(10,0) [10] */
    AHRS_EKF_u.data[(11U * 1U) + 0U] += delta_u11;                                /* AHRS_EKF_u(11,0) [11] */

    return;
}

//---------------------------------Update with gyro-----------------------------------------//
void AHRS_PX4_EKF_updateGyro(axis3f_t gyro) {
    matrix_t deltaM;
    matrixInit(&deltaM, 3, 1);

    /* C matrix */
    matrixZeros(&_C);
    _C.data[(0U * 12U) + 0U] = 1.0f; /* _C(0,0) [0] */
    _C.data[(1U * 12U) + 1U] = 1.0f; /* _C(1,1) [13] */
    _C.data[(2U * 12U) + 2U] = 1.0f; /* _C(2,2) [26] */

    /* Delta measures */
    deltaM.data[(0U * 1U) + 0U] = gyro.x - AHRS_EKF_u.data[(0U * 1U) + 0U]; /* deltaM(0,0) [0], AHRS_EKF_u(0,0) [0] */
    deltaM.data[(1U * 1U) + 0U] = gyro.y - AHRS_EKF_u.data[(1U * 1U) + 0U]; /* deltaM(1,0) [1], AHRS_EKF_u(1,0) [1] */
    deltaM.data[(2U * 1U) + 0U] = gyro.z - AHRS_EKF_u.data[(2U * 1U) + 0U]; /* deltaM(2,0) [2], AHRS_EKF_u(2,0) [2] */

    /* Gain matrix K */
    /*  _M = QuadProd(_C, _P) + _R_gyro; */
    QuadProd(&_C, &_P, &_M);
    matrixAdd(&_M, &_R_gyro, &_M);
    /* _K = _P * (~_C) * (!_M); */
    matrixMult_rhsT(&_P, &_C, &TMP1); //TMP1 contains _P * (~_C)
    //matrixInversed(&_M, &TMP2);       //TMP2 contains (!_M)
    (void)matrixInversed_SPD3x3(&_M, &TMP2); //TMP2 contains (!_M)
    matrixMult(&TMP1, &TMP2, &_K);

    /* Correct state vector */
    //u += _K * deltaM
    matrixMult(&_K, &deltaM, &TMP3);
    matrixAdd(&AHRS_EKF_u, &TMP3, &AHRS_EKF_u);

    /* Updated P matrix */
    //_P -= _K * _C * _P;
    //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
    matrixMult(&_K, &_C, &TMP4);
    matrixMult(&TMP4, &_P, &TMP5);
    matrixSub(&_P, &TMP5, &_P);

    matrixDelete(&deltaM);

    return;
}

//---------------------------------Update with accel----------------------------------------//
void AHRS_PX4_EKF_updateAccel(axis3f_t accel) {
    matrix_t deltaM;
    matrixInit(&deltaM, 3, 1);

    /* C matrix */
    matrixZeros(&_C);
    _C.data[(0U * 12U) + 6U] = 1.0f; /* _C(0,6) [6] */
    _C.data[(1U * 12U) + 7U] = 1.0f; /* _C(1,7) [19] */
    _C.data[(2U * 12U) + 8U] = 1.0f; /* _C(2,8) [32] */

    /* Delta measures */
    deltaM.data[(0U * 1U) + 0U] = accel.x - AHRS_EKF_u.data[(6U * 1U) + 0U]; /* deltaM(0,0) [0], AHRS_EKF_u(6,0) [6] */
    deltaM.data[(1U * 1U) + 0U] = accel.y - AHRS_EKF_u.data[(7U * 1U) + 0U]; /* deltaM(1,0) [1], AHRS_EKF_u(7,0) [7] */
    deltaM.data[(2U * 1U) + 0U] = accel.z - AHRS_EKF_u.data[(8U * 1U) + 0U]; /* deltaM(2,0) [2], AHRS_EKF_u(8,0) [8] */

    /* Gain matrix K */
    /*  _M = QuadProd(_C, _P) + _R_gyro; */
    QuadProd(&_C, &_P, &_M);
    matrixAdd(&_M, &_R_acc, &_M);
    /* _K = _P * (~_C) * (!_M); */
    matrixMult_rhsT(&_P, &_C, &TMP1); //TMP1 contains _P * (~_C)
    //matrixInversed(&_M, &TMP2);       //TMP2 contains (!_M)
    (void)matrixInversed_SPD3x3(&_M, &TMP2); //TMP2 contains (!_M)
    matrixMult(&TMP1, &TMP2, &_K);

    /* Correct state vector */
    //u += _K * deltaM
    matrixMult(&_K, &deltaM, &TMP3);
    matrixAdd(&AHRS_EKF_u, &TMP3, &AHRS_EKF_u);

    /* Updated P matrix */
    //_P -= _K * _C * _P;
    //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
    matrixMult(&_K, &_C, &TMP4);
    matrixMult(&TMP4, &_P, &TMP5);
    matrixSub(&_P, &TMP5, &_P);

    matrixDelete(&deltaM);

    return;
}

//----------------------------------Update with mag-----------------------------------------//
void AHRS_PX4_EKF_updateMag(axis3f_t mag) {

    matrix_t deltaM;
    matrixInit(&deltaM, 3, 1);

    /* C matrix */
    matrixZeros(&_C);
    _C.data[(0U * 12U) + 9U] = 1.0f;  /* _C(0,9) [9] */
    _C.data[(1U * 12U) + 10U] = 1.0f; /* _C(1,10) [22] */
    _C.data[(2U * 12U) + 11U] = 1.0f; /* _C(2,11) [35] */

    /* Delta measures */
    deltaM.data[(0U * 1U) + 0U] = mag.x - AHRS_EKF_u.data[(9U * 1U) + 0U];  /* deltaM(0,0) [0], AHRS_EKF_u(9,0) [9] */
    deltaM.data[(1U * 1U) + 0U] = mag.y - AHRS_EKF_u.data[(10U * 1U) + 0U]; /* deltaM(1,0) [1], AHRS_EKF_u(10,0) [10] */
    deltaM.data[(2U * 1U) + 0U] = mag.z - AHRS_EKF_u.data[(11U * 1U) + 0U]; /* deltaM(2,0) [2], AHRS_EKF_u(11,0) [11] */

    /* Gain matrix K */
    /*  _M = QuadProd(_C, _P) + _R_gyro; */
    QuadProd(&_C, &_P, &_M);
    matrixAdd(&_M, &_R_mag, &_M);
    /* _K = _P * (~_C) * (!_M); */
    matrixMult_rhsT(&_P, &_C, &TMP1); //TMP1 contains _P * (~_C)
    //matrixInversed(&_M, &TMP2);       //TMP2 contains (!_M)
    (void)matrixInversed_SPD3x3(&_M, &TMP2); //TMP2 contains (!_M)
    matrixMult(&TMP1, &TMP2, &_K);

    /* Correct state vector */
    //u += _K * deltaM
    matrixMult(&_K, &deltaM, &TMP3);
    matrixAdd(&AHRS_EKF_u, &TMP3, &AHRS_EKF_u);

    /* Updated P matrix */
    //_P -= _K * _C * _P;
    //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
    matrixMult(&_K, &_C, &TMP4);
    matrixMult(&TMP4, &_P, &TMP5);
    matrixSub(&_P, &TMP5, &_P);

    matrixDelete(&deltaM);

    return;
}

//--------------------------------Compute euler angles--------------------------------------//
void AHRS_PX4_EKF_calculateAngles(axis3f_t* angles) {

    /* Normalize accelerometer estimate */
    float inv_norm = INVSQRT(AHRS_EKF_u.data[(6U * 1U) + 0U] * AHRS_EKF_u.data[(6U * 1U) + 0U]
                             + AHRS_EKF_u.data[(7U * 1U) + 0U] * AHRS_EKF_u.data[(7U * 1U) + 0U]   /* AHRS_EKF_u(6,0) [6], AHRS_EKF_u(7,0) [7] */
                             + AHRS_EKF_u.data[(8U * 1U) + 0U] * AHRS_EKF_u.data[(8U * 1U) + 0U]); /* AHRS_EKF_u(8,0) [8] */
    if (isnan(inv_norm) || isinf(inv_norm)) {
        inv_norm = 1.0f / constG;
    }
    float ax = AHRS_EKF_u.data[(6U * 1U) + 0U] * inv_norm; /* AHRS_EKF_u(6,0) [6] */
    float ay = AHRS_EKF_u.data[(7U * 1U) + 0U] * inv_norm; /* AHRS_EKF_u(7,0) [7] */
    float az = AHRS_EKF_u.data[(8U * 1U) + 0U] * inv_norm; /* AHRS_EKF_u(8,0) [8] */

    /* Normalize magnetometer estimate */
    inv_norm = INVSQRT(AHRS_EKF_u.data[(9U * 1U) + 0U] * AHRS_EKF_u.data[(9U * 1U) + 0U]
                       + AHRS_EKF_u.data[(10U * 1U) + 0U] * AHRS_EKF_u.data[(10U * 1U) + 0U]   /* AHRS_EKF_u(9,0) [9], AHRS_EKF_u(10,0) [10] */
                       + AHRS_EKF_u.data[(11U * 1U) + 0U] * AHRS_EKF_u.data[(11U * 1U) + 0U]); /* AHRS_EKF_u(11,0) [11] */
    if (isnan(inv_norm) || isinf(inv_norm)) {
        inv_norm = 1.0f;
    }
    float mx = AHRS_EKF_u.data[(9U * 1U) + 0U] * inv_norm;  /* AHRS_EKF_u(9,0) [9] */
    float my = AHRS_EKF_u.data[(10U * 1U) + 0U] * inv_norm; /* AHRS_EKF_u(10,0) [10] */
    float mz = AHRS_EKF_u.data[(11U * 1U) + 0U] * inv_norm; /* AHRS_EKF_u(11,0) [11] */

    /* Compute Euler angles */
    angles->x = atan2f(-ay, -az);
    angles->y = asinf(ax);
    float sPhi = SIN(angles->x);
    float cPhi = COS(angles->x);
    float sTheta = ax;
    float cTheta = COS(angles->y);
    float Yh = (my * cPhi) - (mz * sPhi);
    float Xh = (mx * cTheta) + (((my * sPhi) + (mz * cPhi)) * sTheta);
    angles->z = atan2f(-Yh, Xh);

    return;
}

//--------------------------------Set inclination angle--------------------------------------//
void AHRS_Attitude_PX4_EKF_setInclination(float incl_angle) {

    AHRS_EKF_u.data[(9U * 1U) + 0U] = COS(incl_angle);  /* AHRS_EKF_u(9,0) [9] */
    AHRS_EKF_u.data[(10U * 1U) + 0U] = 0;               /* AHRS_EKF_u(10,0) [10] */
    AHRS_EKF_u.data[(11U * 1U) + 0U] = SIN(incl_angle); /* AHRS_EKF_u(11,0) [11] */

    return;
}

//----------------------------------Set process noises---------------------------------------//
void AHRS_Attitude_PX4_EKF_setProcessNoise(float rot_sp, float rot_acc, float acc, float mag) {

    _Q.data[(0U * 12U) + 0U] = rot_sp * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;  /* _Q(0,0) [0] */
    _Q.data[(1U * 12U) + 1U] = rot_sp * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;  /* _Q(1,1) [13] */
    _Q.data[(2U * 12U) + 2U] = rot_sp * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;  /* _Q(2,2) [26] */
    _Q.data[(3U * 12U) + 3U] = rot_acc * configAHRS_PX4_EKF_PRED_LOOP_TIME_S; /* _Q(3,3) [39] */
    _Q.data[(4U * 12U) + 4U] = rot_acc * configAHRS_PX4_EKF_PRED_LOOP_TIME_S; /* _Q(4,4) [52] */
    _Q.data[(5U * 12U) + 5U] = rot_acc * configAHRS_PX4_EKF_PRED_LOOP_TIME_S; /* _Q(5,5) [65] */
    _Q.data[(6U * 12U) + 6U] = acc * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;     /* _Q(6,6) [78] */
    _Q.data[(7U * 12U) + 7U] = acc * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;     /* _Q(7,7) [91] */
    _Q.data[(8U * 12U) + 8U] = acc * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;     /* _Q(8,8) [104] */
    _Q.data[(9U * 12U) + 9U] = mag * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;     /* _Q(9,9) [117] */
    _Q.data[(10U * 12U) + 10U] = mag * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;   /* _Q(10,10) [130] */
    _Q.data[(11U * 12U) + 11U] = mag * configAHRS_PX4_EKF_PRED_LOOP_TIME_S;   /* _Q(11,11) [143] */

    return;
}

//------------------------------------Set gyro noises----------------------------------------//
void AHRS_Attitude_PX4_EKF_setGyroNoise(float g) {

    float inv_loop_time = 1.0f / configAHRS_PX4_EKF_GYRO_LOOP_TIME_S;
    _R_gyro.data[(0U * 3U) + 0U] = g * inv_loop_time; /* _R_gyro(0,0) [0] */
    _R_gyro.data[(1U * 3U) + 1U] = g * inv_loop_time; /* _R_gyro(1,1) [4] */
    _R_gyro.data[(2U * 3U) + 2U] = g * inv_loop_time; /* _R_gyro(2,2) [8] */

    return;
}

//-------------------------------------Set acc noises----------------------------------------//
void AHRS_Attitude_PX4_EKF_setAccelNoise(float a) {

    float inv_loop_time = 1.0f / configAHRS_PX4_EKF_ACC_LOOP_TIME_S;
    _R_acc.data[(0U * 3U) + 0U] = a * inv_loop_time; /* _R_acc(0,0) [0] */
    _R_acc.data[(1U * 3U) + 1U] = a * inv_loop_time; /* _R_acc(1,1) [4] */
    _R_acc.data[(2U * 3U) + 2U] = a * inv_loop_time; /* _R_acc(2,2) [8] */

    return;
}

//-------------------------------------Set mag noises----------------------------------------//
void AHRS_Attitude_PX4_EKF_setMagNoise(float m) {

    float inv_loop_time = 1.0f / (float)configAHRS_PX4_EKF_MAG_LOOP_TIME_S;
    _R_mag.data[(0U * 3U) + 0U] = m * inv_loop_time; /* _R_mag(0,0) [0] */
    _R_mag.data[(1U * 3U) + 1U] = m * inv_loop_time; /* _R_mag(1,1) [4] */
    _R_mag.data[(2U * 3U) + 2U] = m * inv_loop_time; /* _R_mag(2,2) [8] */

    return;
}
