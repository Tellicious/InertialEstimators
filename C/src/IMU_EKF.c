/* BEGIN Header */
/**
 ******************************************************************************
 * \file            IMU_EKF.c
 * \author          Andrea Vivani
 * \brief           Implementation of AV EKF for attitude estimation (excl. Yaw)
 ******************************************************************************
 * \copyright
 *
 * Copyright 2022 Andrea Vivani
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

#include "IMU_EKF.h"
#include "basicMath.h"
#include "matrix.h"
#include "numMethods.h"

/* Private variables ---------------------------------------------------------*/

static matrix_t
    IMU_EKF_u; //state vector (Roll=Phi, Pitch=Theta, Xd, Yd, Zd, c_damp, b_az) angles in rad, angular velocities in rad/s, velocities in m/s, c_damp in N*s/m
static matrix_t _A; //state matrix
static matrix_t _B; //input matrix
static matrix_t _C; //output matrix
static matrix_t _P; //expected errors value matrix
static matrix_t _W; //gyro and acc_z noises covariance matrix (gx, gy, gz, az, c_damp, b_az)
static matrix_t _R; //acc_x and acc_y noises covariance matrix
static matrix_t _M; //temporary matrix
static matrix_t _K; //gain matrix

/* Support and temporary variables */
static float _r_vxy;
static float _r_vz;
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
static void IMU_EKF_seedCovariance(void) {
    matrixZeros(&_P);
    _P.data[(0U * IMU_EKF_STATE_SIZE) + 0U] = configIMU_EKF_P0_ANGLES_STD * configIMU_EKF_P0_ANGLES_STD; /* _P(0,0) [0] */
    _P.data[(1U * IMU_EKF_STATE_SIZE) + 1U] = configIMU_EKF_P0_ANGLES_STD * configIMU_EKF_P0_ANGLES_STD; /* _P(1,1) [8] */
    _P.data[(2U * IMU_EKF_STATE_SIZE) + 2U] = configIMU_EKF_P0_VXY_STD * configIMU_EKF_P0_VXY_STD;       /* _P(2,2) [16] */
    _P.data[(3U * IMU_EKF_STATE_SIZE) + 3U] = configIMU_EKF_P0_VXY_STD * configIMU_EKF_P0_VXY_STD;       /* _P(3,3) [24] */
    _P.data[(4U * IMU_EKF_STATE_SIZE) + 4U] = configIMU_EKF_P0_VZ_STD * configIMU_EKF_P0_VZ_STD;         /* _P(4,4) [32] */
    _P.data[(5U * IMU_EKF_STATE_SIZE) + 5U] = configIMU_EKF_P0_C_DAMP_STD * configIMU_EKF_P0_C_DAMP_STD; /* _P(5,5) [40] */
    _P.data[(6U * IMU_EKF_STATE_SIZE) + 6U] = configIMU_EKF_P0_B_AZ_STD * configIMU_EKF_P0_B_AZ_STD;     /* _P(6,6) [48] */

    return;
}

/* Functions -----------------------------------------------------------------*/

void IMU_EKF_init(axis3f_t* angles, axis3f_t* velocities) {

    /* Initialize matrices (7-state: phi, theta, vx, vy, vz, c_damp, b_az) */
    (void)matrixInit(&IMU_EKF_u, IMU_EKF_STATE_SIZE, 1);
    (void)matrixInit(&_A, IMU_EKF_STATE_SIZE, IMU_EKF_STATE_SIZE);
    (void)matrixInit(&_B, IMU_EKF_STATE_SIZE, 6);
    (void)matrixInit(&_C, 2, IMU_EKF_STATE_SIZE);
    (void)matrixInit(&_P, IMU_EKF_STATE_SIZE, IMU_EKF_STATE_SIZE);
    (void)matrixInit(&_W, 6, 6);
    (void)matrixInit(&_R, 2, 2);
    (void)matrixInit(&_M, 2, 2);
    (void)matrixInit(&_K, IMU_EKF_STATE_SIZE, 2);
    (void)matrixInit(&TMP1, IMU_EKF_STATE_SIZE, 2);
    (void)matrixInit(&TMP2, 2, 2);
    (void)matrixInit(&TMP3, IMU_EKF_STATE_SIZE, 1);
    (void)matrixInit(&TMP4, IMU_EKF_STATE_SIZE, IMU_EKF_STATE_SIZE);
    (void)matrixInit(&TMP5, IMU_EKF_STATE_SIZE, IMU_EKF_STATE_SIZE);

    /* Initial state */
    IMU_EKF_u.data[(0U * 1U) + 0U] = configIMU_EKF_PHI0;    /* IMU_EKF_u(0,0) [0] */
    IMU_EKF_u.data[(1U * 1U) + 0U] = configIMU_EKF_THETA0;  /* IMU_EKF_u(1,0) [1] */
    IMU_EKF_u.data[(5U * 1U) + 0U] = configIMU_EKF_C_DAMP0; /* IMU_EKF_u(5,0) [5] */

    /* Process-noise covariance _W (dt-scaled): gx, gy, gz, az, c_damp */
    _W.data[(0U * 6U) + 0U] = configIMU_EKF_GXY_NOISE * configIMU_EKF_LOOP_TIME_S;    /* _W(0,0) [0] */
    _W.data[(1U * 6U) + 1U] = configIMU_EKF_GXY_NOISE * configIMU_EKF_LOOP_TIME_S;    /* _W(1,1) [7] */
    _W.data[(2U * 6U) + 2U] = configIMU_EKF_GZ_NOISE * configIMU_EKF_LOOP_TIME_S;     /* _W(2,2) [14] */
    _W.data[(3U * 6U) + 3U] = configIMU_EKF_AZ_NOISE * configIMU_EKF_LOOP_TIME_S;     /* _W(3,3) [21] */
    _W.data[(4U * 6U) + 4U] = configIMU_EKF_C_DAMP_NOISE * configIMU_EKF_LOOP_TIME_S; /* _W(4,4) [28] */
    _W.data[(5U * 6U) + 5U] = configIMU_EKF_B_AZ_NOISE * configIMU_EKF_LOOP_TIME_S;   /* _W(5,5) [35] */

    /* Measurement-noise covariances */
    _R.data[(0U * 2U) + 0U] = configIMU_EKF_AXY_NOISE / configIMU_EKF_LOOP_TIME_S; /* _R(0,0) [0] */
    _R.data[(1U * 2U) + 1U] = configIMU_EKF_AXY_NOISE / configIMU_EKF_LOOP_TIME_S; /* _R(1,1) [3] */
    _r_vxy = configIMU_EKF_VXY_NOISE;
    _r_vz = configIMU_EKF_VZ_NOISE;
    _r_vd = configIMU_EKF_VD_NOISE;

    /* Seed covariance matrix */
    IMU_EKF_seedCovariance();

    /* Output initial angles/velocities */
    angles->x = IMU_EKF_u.data[(0U * 1U) + 0U]; /* IMU_EKF_u(0,0) [0] */ //u(0,0) is roll according to IMU ref. frame
    angles->y = IMU_EKF_u.data[(1U * 1U) + 0U]; /* IMU_EKF_u(1,0) [1] */ //u(1,0) is pitch according to IMU ref. frame
    velocities->x = IMU_EKF_u.data[(2U * 1U) + 0U];                      /* IMU_EKF_u(2,0) [2] */
    velocities->y = IMU_EKF_u.data[(3U * 1U) + 0U];                      /* IMU_EKF_u(3,0) [3] */
    velocities->z = IMU_EKF_u.data[(4U * 1U) + 0U];                      /* IMU_EKF_u(4,0) [4] */

    return;
}

/*------------------------------------Prediction--------------------------------------------*/
void IMU_EKF_prediction(float az, axis3f_t gyro) {
    float delta_u2;
    float delta_u3;
    float delta_u4;

    /* Trig functions */
    float sPhi = SIN(IMU_EKF_u.data[(0U * 1U) + 0U]);   /* IMU_EKF_u(0,0) [0] */
    float cPhi = COS(IMU_EKF_u.data[(0U * 1U) + 0U]);   /* IMU_EKF_u(0,0) [0] */
    float sTheta = SIN(IMU_EKF_u.data[(1U * 1U) + 0U]); /* IMU_EKF_u(1,0) [1] */
    float cTheta = COS(IMU_EKF_u.data[(1U * 1U) + 0U]); /* IMU_EKF_u(1,0) [1] */
    /* Keep cos(pitch) away from zero so that 1 / cos(pitch) stays finite at +-90 degrees of pitch */
    if ((cTheta < configIMU_EKF_C_THETA_MIN) && (cTheta > -configIMU_EKF_C_THETA_MIN)) {
        cTheta = (cTheta < 0.0f) ? -configIMU_EKF_C_THETA_MIN : configIMU_EKF_C_THETA_MIN;
    }
    float inv_cTheta = 1.0f / cTheta;
    float tTheta = sTheta * inv_cTheta;
    float tmp1 = (sPhi * gyro.y) + (cPhi * gyro.z);
    float tmp2 = (cPhi * gyro.y) - (sPhi * gyro.z);

    /* Clamp c_damp to avoid instability */
    IMU_EKF_u.data[(5U * 1U) + 0U] = CONSTRAIN(IMU_EKF_u.data[(5U * 1U) + 0U], configIMU_EKF_C_DAMP_MIN, configIMU_EKF_C_DAMP_MAX); /* IMU_EKF_u(5,0) [5] */

    /* A matrix */
    //_A.zeros(); //zeros or not?
    _A.data[(0U * IMU_EKF_STATE_SIZE) + 0U] = 1.0f + (configIMU_EKF_LOOP_TIME_S * (tmp2 * tTheta));                /* _A(0,0) [0] */
    _A.data[(0U * IMU_EKF_STATE_SIZE) + 1U] = configIMU_EKF_LOOP_TIME_S * (tmp1 * (inv_cTheta * inv_cTheta));      /* _A(0,1) [1] */
    _A.data[(1U * IMU_EKF_STATE_SIZE) + 0U] = -configIMU_EKF_LOOP_TIME_S * tmp1;                                   /* _A(1,0) [7] */
    _A.data[(1U * IMU_EKF_STATE_SIZE) + 1U] = 1.0f;                                                                /* _A(1,1) [8] */
    _A.data[(2U * IMU_EKF_STATE_SIZE) + 1U] = -configIMU_EKF_LOOP_TIME_S * (constG * cTheta);                      /* _A(2,1) [15] */
    _A.data[(2U * IMU_EKF_STATE_SIZE) + 2U] = 1.0f - (configIMU_EKF_LOOP_TIME_S * IMU_EKF_u.data[(5U * 1U) + 0U]); /* _A(2,2) [16], IMU_EKF_u(5,0) [5] */
    _A.data[(2U * IMU_EKF_STATE_SIZE) + 3U] = configIMU_EKF_LOOP_TIME_S * gyro.z;                                  /* _A(2,3) [17] */
    _A.data[(2U * IMU_EKF_STATE_SIZE) + 4U] = -configIMU_EKF_LOOP_TIME_S * gyro.y;                                 /* _A(2,4) [18] */
    _A.data[(2U * IMU_EKF_STATE_SIZE) + 5U] = -configIMU_EKF_LOOP_TIME_S * IMU_EKF_u.data[(2U * 1U) + 0U];         /* _A(2,5) [19], IMU_EKF_u(2,0) [2] */
    _A.data[(3U * IMU_EKF_STATE_SIZE) + 0U] = configIMU_EKF_LOOP_TIME_S * (constG * (cPhi * cTheta));              /* _A(3,0) [21] */
    _A.data[(3U * IMU_EKF_STATE_SIZE) + 1U] = -configIMU_EKF_LOOP_TIME_S * (constG * (sPhi * sTheta));             /* _A(3,1) [22] */
    _A.data[(3U * IMU_EKF_STATE_SIZE) + 2U] = -configIMU_EKF_LOOP_TIME_S * gyro.z;                                 /* _A(3,2) [23] */
    _A.data[(3U * IMU_EKF_STATE_SIZE) + 3U] = 1.0f - (configIMU_EKF_LOOP_TIME_S * IMU_EKF_u.data[(5U * 1U) + 0U]); /* _A(3,3) [24], IMU_EKF_u(5,0) [5] */
    _A.data[(3U * IMU_EKF_STATE_SIZE) + 4U] = configIMU_EKF_LOOP_TIME_S * gyro.x;                                  /* _A(3,4) [25] */
    _A.data[(3U * IMU_EKF_STATE_SIZE) + 5U] = -configIMU_EKF_LOOP_TIME_S * IMU_EKF_u.data[(3U * 1U) + 0U];         /* _A(3,5) [26], IMU_EKF_u(3,0) [3] */
    _A.data[(4U * IMU_EKF_STATE_SIZE) + 0U] = -configIMU_EKF_LOOP_TIME_S * (constG * (cTheta * sPhi));             /* _A(4,0) [28] */
    _A.data[(4U * IMU_EKF_STATE_SIZE) + 1U] = -configIMU_EKF_LOOP_TIME_S * (constG * (cPhi * sTheta));             /* _A(4,1) [29] */
    _A.data[(4U * IMU_EKF_STATE_SIZE) + 2U] = configIMU_EKF_LOOP_TIME_S * gyro.y;                                  /* _A(4,2) [30] */
    _A.data[(4U * IMU_EKF_STATE_SIZE) + 3U] = -configIMU_EKF_LOOP_TIME_S * gyro.x;                                 /* _A(4,3) [31] */
    _A.data[(4U * IMU_EKF_STATE_SIZE) + 4U] = 1.0f;                                                                /* _A(4,4) [32] */
    _A.data[(4U * IMU_EKF_STATE_SIZE) + 6U] = -configIMU_EKF_LOOP_TIME_S;                                          /* _A(4,6) [34] */
    _A.data[(5U * IMU_EKF_STATE_SIZE) + 5U] = 1.0f;                                                                /* _A(5,5) [40] */
    _A.data[(6U * IMU_EKF_STATE_SIZE) + 6U] = 1.0f;                                                                /* _A(6,6) [48] */

    /* B matrix */
    //_B.zeros(); //zeros or not?
    _B.data[(0U * 6U) + 0U] = 1.0f;                            /* _B(0,0) [0] */
    _B.data[(0U * 6U) + 1U] = sPhi * tTheta;                   /* _B(0,1) [1] */
    _B.data[(0U * 6U) + 2U] = cPhi * tTheta;                   /* _B(0,2) [2] */
    _B.data[(1U * 6U) + 1U] = cPhi;                            /* _B(1,1) [7] */
    _B.data[(1U * 6U) + 2U] = -sPhi;                           /* _B(1,2) [8] */
    _B.data[(2U * 6U) + 1U] = -IMU_EKF_u.data[(4U * 1U) + 0U]; /* _B(2,1) [13], IMU_EKF_u(4,0) [4] */
    _B.data[(2U * 6U) + 2U] = IMU_EKF_u.data[(3U * 1U) + 0U];  /* _B(2,2) [14], IMU_EKF_u(3,0) [3] */
    _B.data[(3U * 6U) + 0U] = IMU_EKF_u.data[(4U * 1U) + 0U];  /* _B(3,0) [18], IMU_EKF_u(4,0) [4] */
    _B.data[(3U * 6U) + 2U] = -IMU_EKF_u.data[(2U * 1U) + 0U]; /* _B(3,2) [20], IMU_EKF_u(2,0) [2] */
    _B.data[(4U * 6U) + 0U] = -IMU_EKF_u.data[(3U * 1U) + 0U]; /* _B(4,0) [24], IMU_EKF_u(3,0) [3] */
    _B.data[(4U * 6U) + 1U] = IMU_EKF_u.data[(2U * 1U) + 0U];  /* _B(4,1) [25], IMU_EKF_u(2,0) [2] */
    _B.data[(4U * 6U) + 3U] = 1.0f;                            /* _B(4,3) [27] */
    _B.data[(5U * 6U) + 4U] = 1.0f;                            /* _B(5,4) [34] */
    _B.data[(6U * 6U) + 5U] = 1.0f;                            /* _B(6,5) [41] */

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
    IMU_EKF_u.data[(0U * 1U) + 0U] += configIMU_EKF_LOOP_TIME_S * (gyro.x + (tmp1 * tTheta)); /* IMU_EKF_u(0,0) [0] */
    IMU_EKF_u.data[(1U * 1U) + 0U] += configIMU_EKF_LOOP_TIME_S * tmp2;                       /* IMU_EKF_u(1,0) [1] */
    delta_u2 = configIMU_EKF_LOOP_TIME_S
               * ((((IMU_EKF_u.data[(3U * 1U) + 0U] * gyro.z) - (IMU_EKF_u.data[(4U * 1U) + 0U] * gyro.y))
                   - (IMU_EKF_u.data[(5U * 1U) + 0U] * IMU_EKF_u.data[(2U * 1U) + 0U]))
                  - (constG * sTheta)); /* IMU_EKF_u(3,0) [3], IMU_EKF_u(4,0) [4], IMU_EKF_u(5,0) [5], IMU_EKF_u(2,0) [2] */
    delta_u3 = configIMU_EKF_LOOP_TIME_S
               * ((((IMU_EKF_u.data[(4U * 1U) + 0U] * gyro.x) - (IMU_EKF_u.data[(2U * 1U) + 0U] * gyro.z))
                   - (IMU_EKF_u.data[(5U * 1U) + 0U]
                      * IMU_EKF_u.data[(3U * 1U) + 0U])) /* IMU_EKF_u(4,0) [4], IMU_EKF_u(2,0) [2], IMU_EKF_u(5,0) [5], IMU_EKF_u(3,0) [3] */
                  + ((constG * sPhi) * cTheta));
    delta_u4 = configIMU_EKF_LOOP_TIME_S
               * ((((az - IMU_EKF_u.data[(6U * 1U) + 0U]) + (constG * (cPhi * cTheta))) + (gyro.y * IMU_EKF_u.data[(2U * 1U) + 0U]))
                  - (gyro.x * IMU_EKF_u.data[(3U * 1U) + 0U])); /* IMU_EKF_u(6,0) [6], IMU_EKF_u(2,0) [2], IMU_EKF_u(3,0) [3] */
    IMU_EKF_u.data[(2U * 1U) + 0U] += delta_u2;                 /* IMU_EKF_u(2,0) [2] */
    IMU_EKF_u.data[(3U * 1U) + 0U] += delta_u3;                 /* IMU_EKF_u(3,0) [3] */
    IMU_EKF_u.data[(4U * 1U) + 0U] += delta_u4;                 /* IMU_EKF_u(4,0) [4] */
    // ELEM(IMU_EKF_u, 5,0) += 0;
    // ELEM(IMU_EKF_u, 6,0) += 0;

    return;
}

/*---------------------------------Update with accel---------------------------------------*/
void IMU_EKF_updateAccel(axis3f_t* angles, axis3f_t* velocities, axis3f_t accel) {
    matrix_t deltaM;
    (void)matrixInit(&deltaM, 2, 1);

    /* C matrix */
    //_C.zeros(); //zeros or not?
    _C.data[(0U * IMU_EKF_STATE_SIZE) + 2U] = -IMU_EKF_u.data[(5U * 1U) + 0U]; /* _C(0,2) [2], IMU_EKF_u(5,0) [5] */
    _C.data[(0U * IMU_EKF_STATE_SIZE) + 5U] = -IMU_EKF_u.data[(2U * 1U) + 0U]; /* _C(0,5) [5], IMU_EKF_u(2,0) [2] */
    _C.data[(1U * IMU_EKF_STATE_SIZE) + 3U] = -IMU_EKF_u.data[(5U * 1U) + 0U]; /* _C(1,3) [10], IMU_EKF_u(5,0) [5] */
    _C.data[(1U * IMU_EKF_STATE_SIZE) + 5U] = -IMU_EKF_u.data[(3U * 1U) + 0U]; /* _C(1,5) [12], IMU_EKF_u(3,0) [3] */

    /* Delta measures */
    deltaM.data[(0U * 1U) + 0U] =
        accel.x + (IMU_EKF_u.data[(5U * 1U) + 0U] * IMU_EKF_u.data[(2U * 1U) + 0U]); /* deltaM(0,0) [0], IMU_EKF_u(5,0) [5], IMU_EKF_u(2,0) [2] */
    deltaM.data[(1U * 1U) + 0U] =
        accel.y + (IMU_EKF_u.data[(5U * 1U) + 0U] * IMU_EKF_u.data[(3U * 1U) + 0U]); /* deltaM(1,0) [1], IMU_EKF_u(5,0) [5], IMU_EKF_u(3,0) [3] */

    /* Gain matrix K */
    //_M = QuadProd(_C, _P) + _R;
    QuadProd(&_C, &_P, &_M);
    matrixAdd(&_M, &_R, &_M);
    //_K = _P * (~_C) * (!_M);
    matrixMult_rhsT(&_P, &_C, &TMP1); //TMP1 contains _P * (~_C)
    //(void)matrixInversed_SPD(&_M, &TMP2); //TMP2 contains (!_M)
    (void)matrixInversed_SPD2x2(&_M, &TMP2); //TMP2 contains (!_M)

    /* Innovation gate on NIS = νᵀM⁻¹ν */
    float d0 = deltaM.data[(0U * 1U) + 0U]; /* deltaM(0,0) [0] */
    float d1 = deltaM.data[(1U * 1U) + 0U]; /* deltaM(1,0) [1] */
    float nis = (d0 * ((TMP2.data[(0U * 2U) + 0U] * d0) + (TMP2.data[(0U * 2U) + 1U] * d1)))
                + (d1 * ((TMP2.data[(1U * 2U) + 0U] * d0) + (TMP2.data[(1U * 2U) + 1U] * d1))); /* TMP2(0,0) [0], TMP2(0,1) [1], TMP2(1,0) [2], TMP2(1,1) [3] */
    if (nis <= configIMU_EKF_NIS_GATE_2DOF) {
        matrixMult(&TMP1, &TMP2, &_K);

        /* Correct state vector */
        //u += _K * deltaM
        matrixMult(&_K, &deltaM, &TMP3);
        matrixAdd(&IMU_EKF_u, &TMP3, &IMU_EKF_u);

        /* Updated P matrix */
        //_P -= _K * _C * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&_K, &_C, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = IMU_EKF_u.data[(0U * 1U) + 0U]; /* IMU_EKF_u(0,0) [0] */ //u(0,0) is roll according to IMU ref. frame
    angles->y = IMU_EKF_u.data[(1U * 1U) + 0U]; /* IMU_EKF_u(1,0) [1] */ //u(1,0) is pitch according to IMU ref. frame

    /* Set velocities */
    velocities->x = IMU_EKF_u.data[(2U * 1U) + 0U]; /* IMU_EKF_u(2,0) [2] */ //u(2,0) is speed along local x axis according to IMU ref. frame
    velocities->y = IMU_EKF_u.data[(3U * 1U) + 0U]; /* IMU_EKF_u(3,0) [3] */ //u(3,0) is speed along local y axis according to IMU ref. frame
    velocities->z = IMU_EKF_u.data[(4U * 1U) + 0U]; /* IMU_EKF_u(4,0) [4] */ //u(4,0) is speed along local z axis according to IMU ref. frame

    (void)matrixDelete(&deltaM);
    return;
}

/*------------------------Update with velocity along x,y local-----------------------------*/
void IMU_EKF_updateVelXY(axis3f_t* angles, axis3f_t* velocities, float vx, float vy, float dt_s) {
    matrix_t deltaM;
    matrix_t R_tmp;
    matrix_t C_tmp;

    (void)matrixInit(&deltaM, 2, 1);
    (void)matrixInit(&R_tmp, 2, 2);
    (void)matrixInit(&C_tmp, 2, IMU_EKF_STATE_SIZE);

    /* R matrix */
    R_tmp.data[(0U * 2U) + 0U] = _r_vxy / dt_s;              /* R_tmp(0,0) [0] */
    R_tmp.data[(1U * 2U) + 1U] = R_tmp.data[(0U * 2U) + 0U]; /* R_tmp(1,1) [3], R_tmp(0,0) [0] */

    /* C matrix */
    C_tmp.data[(0U * IMU_EKF_STATE_SIZE) + 2U] = 1.0f; /* C_tmp(0,2) [2] */
    C_tmp.data[(1U * IMU_EKF_STATE_SIZE) + 3U] = 1.0f; /* C_tmp(1,3) [10] */

    /* Delta measures */
    deltaM.data[(0U * 1U) + 0U] = vx - IMU_EKF_u.data[(2U * 1U) + 0U]; /* deltaM(0,0) [0], IMU_EKF_u(2,0) [2] */
    deltaM.data[(1U * 1U) + 0U] = vy - IMU_EKF_u.data[(3U * 1U) + 0U]; /* deltaM(1,0) [1], IMU_EKF_u(3,0) [3] */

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
    if (nis <= configIMU_EKF_NIS_GATE_2DOF) {
        matrixMult(&TMP1, &TMP2, &_K);

        /* Correct state vector */
        //u += _K * deltaM;
        matrixMult(&_K, &deltaM, &TMP3);
        matrixAdd(&IMU_EKF_u, &TMP3, &IMU_EKF_u);

        /* Updated P matrix */
        //_P -= _K * C_tmp * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&_K, &C_tmp, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = IMU_EKF_u.data[(0U * 1U) + 0U]; /* IMU_EKF_u(0,0) [0] */ //u(0,0) is roll according to IMU ref. frame
    angles->y = IMU_EKF_u.data[(1U * 1U) + 0U]; /* IMU_EKF_u(1,0) [1] */ //u(1,0) is pitch according to IMU ref. frame

    /* Set velocities */
    velocities->x = IMU_EKF_u.data[(2U * 1U) + 0U]; /* IMU_EKF_u(2,0) [2] */ //u(2,0) is speed along local x axis according to IMU ref. frame
    velocities->y = IMU_EKF_u.data[(3U * 1U) + 0U]; /* IMU_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->z = IMU_EKF_u.data[(4U * 1U) + 0U]; /* IMU_EKF_u(4,0) [4] */ //u(4,0) is speed along local x axis according to IMU ref. frame

    (void)matrixDelete(&deltaM);
    (void)matrixDelete(&R_tmp);
    (void)matrixDelete(&C_tmp);

    return;
}

/*-------------------------Update with velocity along z local-------------------------------*/
void IMU_EKF_updateVelZ(axis3f_t* angles, axis3f_t* velocities, float vz, float dt_s) {
    matrix_t C_tmp;
    matrix_t K;

    (void)matrixInit(&C_tmp, 1, IMU_EKF_STATE_SIZE);
    (void)matrixInit(&K, IMU_EKF_STATE_SIZE, 1);

    /* C matrix */
    C_tmp.data[(0U * IMU_EKF_STATE_SIZE) + 4U] = 1.0f; /* C_tmp(0,4) [4] */

    /* Delta measures */
    float deltaM = vz - IMU_EKF_u.data[(4U * 1U) + 0U]; /* IMU_EKF_u(4,0) [4] */

    /* Gain matrix K (change K with _K in correction and update of P) */
    /*_M = QuadProd(C_tmp,_P) + (_r_vz / dt_s);
   _K = _P * (~C_tmp) * (!_M);*/

    /* Faster Gain matrix K */
    float inv_m = 1.0f / (_P.data[(4U * IMU_EKF_STATE_SIZE) + 4U] + (_r_vz / dt_s)); /* _P(4,4) [32] */

    /* Innovation gate on NIS = νᵀM⁻¹ν */
    float nis = (deltaM * deltaM) * inv_m;
    if (nis <= configIMU_EKF_NIS_GATE_1DOF) {
        for (uint8_t i = 0; i < _P.rows; i++) {
            K.data[(i * 1U) + 0U] = _P.data[(i * IMU_EKF_STATE_SIZE) + 4U] * inv_m; /* K(i,0), _P(i,4) */
        }

        /* Correct state vector */
        //u += K * deltaM;
        matrixMultScalar(&K, deltaM, &TMP3);
        matrixAdd(&IMU_EKF_u, &TMP3, &IMU_EKF_u);

        /* Updated P matrix */
        //_P -= K * C_tmp * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&K, &C_tmp, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = IMU_EKF_u.data[(0U * 1U) + 0U]; /* IMU_EKF_u(0,0) [0] */ //u(0,0) is roll according to IMU ref. frame
    angles->y = IMU_EKF_u.data[(1U * 1U) + 0U]; /* IMU_EKF_u(1,0) [1] */ //u(1,0) is pitch according to IMU ref. frame

    /* Set velocities */
    velocities->x = IMU_EKF_u.data[(2U * 1U) + 0U]; /* IMU_EKF_u(2,0) [2] */ //u(2,0) is speed along local x axis according to IMU ref. frame
    velocities->y = IMU_EKF_u.data[(3U * 1U) + 0U]; /* IMU_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->z = IMU_EKF_u.data[(4U * 1U) + 0U]; /* IMU_EKF_u(4,0) [4] */ //u(4,0) is speed along local x axis according to IMU ref. frame

    (void)matrixDelete(&C_tmp);
    (void)matrixDelete(&K);

    return;
}

/*-------------------------Update with velocity along d global-------------------------------*/
void IMU_EKF_updateVelD(axis3f_t* angles, axis3f_t* velocities, float vD, float dt_s) {
    matrix_t C_tmp;
    matrix_t K;
    matrix_t M;

    (void)matrixInit(&C_tmp, 1, IMU_EKF_STATE_SIZE);
    (void)matrixInit(&K, IMU_EKF_STATE_SIZE, 1);
    (void)matrixInit(&M, 1, 1);

    /* Trig functions */
    const float sPhi = SIN(IMU_EKF_u.data[(0U * 1U) + 0U]);   /* IMU_EKF_u(0,0) [0] */
    const float cPhi = COS(IMU_EKF_u.data[(0U * 1U) + 0U]);   /* IMU_EKF_u(0,0) [0] */
    const float sTheta = SIN(IMU_EKF_u.data[(1U * 1U) + 0U]); /* IMU_EKF_u(1,0) [1] */
    const float cTheta = COS(IMU_EKF_u.data[(1U * 1U) + 0U]); /* IMU_EKF_u(1,0) [1] */

    /* C matrix */
    C_tmp.data[(0U * IMU_EKF_STATE_SIZE) + 0U] =
        ((IMU_EKF_u.data[(3U * 1U) + 0U] * cPhi) * cTheta)
        - ((IMU_EKF_u.data[(4U * 1U) + 0U] * cTheta) * sPhi); /* C_tmp(0,0) [0], IMU_EKF_u(3,0) [3], IMU_EKF_u(4,0) [4] */
    C_tmp.data[(0U * IMU_EKF_STATE_SIZE) + 1U] =
        ((-IMU_EKF_u.data[(2U * 1U) + 0U] * cTheta) - ((IMU_EKF_u.data[(4U * 1U) + 0U] * cPhi) * sTheta))
        - ((IMU_EKF_u.data[(3U * 1U) + 0U] * sPhi) * sTheta);   /* C_tmp(0,1) [1], IMU_EKF_u(2,0) [2], IMU_EKF_u(4,0) [4], IMU_EKF_u(3,0) [3] */
    C_tmp.data[(0U * IMU_EKF_STATE_SIZE) + 2U] = -sTheta;       /* C_tmp(0,2) [2] */
    C_tmp.data[(0U * IMU_EKF_STATE_SIZE) + 3U] = cTheta * sPhi; /* C_tmp(0,3) [3] */
    C_tmp.data[(0U * IMU_EKF_STATE_SIZE) + 4U] = cPhi * cTheta; /* C_tmp(0,4) [4] */

    /* Delta measures */
    float deltaM = vD
                   - ((-IMU_EKF_u.data[(2U * 1U) + 0U] * sTheta) + (IMU_EKF_u.data[(3U * 1U) + 0U] * sPhi * cTheta)
                      + (IMU_EKF_u.data[(4U * 1U) + 0U] * cPhi * cTheta)); /* IMU_EKF_u(2,0) [2], IMU_EKF_u(3,0) [3], IMU_EKF_u(4,0) [4] */

    /* Gain matrix K */
    //_M = QuadProd(C_tmp,_P) + (_r_vd / dt_s);
    QuadProd(&C_tmp, &_P, &M);
    M.data[(0U * 1U) + 0U] += (_r_vd / dt_s); /* M(0,0) [0] */

    /* Innovation gate on NIS = νᵀM⁻¹ν */
    float nis = (deltaM * deltaM) / M.data[(0U * 1U) + 0U]; /* M(0,0) [0] */
    if (nis <= configIMU_EKF_NIS_GATE_1DOF) {
        //K = _P * (~C_tmp) * (!_M);
        matrixMult_rhsT(&_P, &C_tmp, &K);
        matrixMultScalar(&K, 1.0f / M.data[(0U * 1U) + 0U], &K); /* M(0,0) [0] */

        /* Correct state vector */
        //u += K * deltaM;
        matrixMultScalar(&K, deltaM, &TMP3);
        matrixAdd(&IMU_EKF_u, &TMP3, &IMU_EKF_u);

        /* Updated P matrix */
        //_P -= _K * C_tmp * _P;
        //_P=(_P+(~_P))*0.5; //guarantees P to be symmetric
        matrixMult(&K, &C_tmp, &TMP4);
        matrixMult(&TMP4, &_P, &TMP5);
        matrixSub(&_P, &TMP5, &_P);
        matrixSymmetric(&_P, &_P);
    }

    /* Set angles */
    angles->x = IMU_EKF_u.data[(0U * 1U) + 0U]; /* IMU_EKF_u(0,0) [0] */ //u(0,0) is roll according to IMU ref. frame
    angles->y = IMU_EKF_u.data[(1U * 1U) + 0U]; /* IMU_EKF_u(1,0) [1] */ //u(1,0) is pitch according to IMU ref. frame

    /* Set velocities */
    velocities->x = IMU_EKF_u.data[(2U * 1U) + 0U]; /* IMU_EKF_u(2,0) [2] */ //u(2,0) is speed along local x axis according to IMU ref. frame
    velocities->y = IMU_EKF_u.data[(3U * 1U) + 0U]; /* IMU_EKF_u(3,0) [3] */ //u(3,0) is speed along local x axis according to IMU ref. frame
    velocities->z = IMU_EKF_u.data[(4U * 1U) + 0U]; /* IMU_EKF_u(4,0) [4] */ //u(4,0) is speed along local x axis according to IMU ref. frame

    (void)matrixDelete(&C_tmp);
    (void)matrixDelete(&K);
    (void)matrixDelete(&M);

    return;
}

/*----------------------------------Starting values----------------------------------------*/
void IMU_EKF_reset(axis3f_t* angles, axis3f_t* velocities, float phi0, float theta0) {
    /* Reset to a known stationary state */
    IMU_EKF_u.data[(0U * 1U) + 0U] = phi0;                  /* IMU_EKF_u(0,0) [0] */
    IMU_EKF_u.data[(1U * 1U) + 0U] = theta0;                /* IMU_EKF_u(1,0) [1] */
    IMU_EKF_u.data[(2U * 1U) + 0U] = 0.0f;                  /* IMU_EKF_u(2,0) [2] */
    IMU_EKF_u.data[(3U * 1U) + 0U] = 0.0f;                  /* IMU_EKF_u(3,0) [3] */
    IMU_EKF_u.data[(4U * 1U) + 0U] = 0.0f;                  /* IMU_EKF_u(4,0) [4] */
    IMU_EKF_u.data[(5U * 1U) + 0U] = configIMU_EKF_C_DAMP0; /* IMU_EKF_u(5,0) [5] */
    IMU_EKF_u.data[(6U * 1U) + 0U] = 0.0f;                  /* IMU_EKF_u(6,0) [6] */

    /* Reset covariance matrix */
    IMU_EKF_seedCovariance();

    /* Output */
    angles->x = IMU_EKF_u.data[(0U * 1U) + 0U];     /* IMU_EKF_u(0,0) [0] */
    angles->y = IMU_EKF_u.data[(1U * 1U) + 0U];     /* IMU_EKF_u(1,0) [1] */
    velocities->x = IMU_EKF_u.data[(2U * 1U) + 0U]; /* IMU_EKF_u(2,0) [2] */
    velocities->y = IMU_EKF_u.data[(3U * 1U) + 0U]; /* IMU_EKF_u(3,0) [3] */
    velocities->z = IMU_EKF_u.data[(4U * 1U) + 0U]; /* IMU_EKF_u(4,0) [4] */

    return;
}

/*------------------------------------Input noises-----------------------------------------*/
void IMU_EKF_setInputNoises(float az, float gxy, float gz, float c_damp, float b_az) {
    _W.data[(0U * 6U) + 0U] = gxy * configIMU_EKF_LOOP_TIME_S;    /* _W(0,0) [0] */
    _W.data[(1U * 6U) + 1U] = gxy * configIMU_EKF_LOOP_TIME_S;    /* _W(1,1) [7] */
    _W.data[(2U * 6U) + 2U] = gz * configIMU_EKF_LOOP_TIME_S;     /* _W(2,2) [14] */
    _W.data[(3U * 6U) + 3U] = az * configIMU_EKF_LOOP_TIME_S;     /* _W(3,3) [21] */
    _W.data[(4U * 6U) + 4U] = c_damp * configIMU_EKF_LOOP_TIME_S; /* _W(4,4) [28] */
    _W.data[(5U * 6U) + 5U] = b_az * configIMU_EKF_LOOP_TIME_S;   /* _W(5,5) [35] */

    return;
}

/*---------------------------------Output accel noises-------------------------------------*/
void IMU_EKF_setAccelNoise(float axy) {
    float inv_loop_time_s = 1.0f / configIMU_EKF_LOOP_TIME_S;
    _R.data[(0U * 2U) + 0U] = axy * inv_loop_time_s; /* _R(0,0) [0] */
    _R.data[(1U * 2U) + 1U] = axy * inv_loop_time_s; /* _R(1,1) [3] */

    return;
}

/*------------------------Output velocity noises along x,y local----------------------------*/
void IMU_EKF_setVelXYNoise(float vxy) {
    _r_vxy = vxy;

    return;
}

/*-------------------------Output velocity noises along z local-----------------------------*/
void IMU_EKF_setVelZNoise(float vz) {
    _r_vz = vz;

    return;
}

/*------------------------Output velocity noises along D global-----------------------------*/
void IMU_EKF_setVelDNoise(float vD) {
    _r_vd = vD;

    return;
}

/*----------------------------Get values from state vector----------------------------------*/
float IMU_EKF_getStateValue(uint8_t idx) {
    if (idx >= IMU_EKF_STATE_SIZE) {
        return 0.0f;
    }

    return IMU_EKF_u.data[(idx * 1U) + 0U]; /* IMU_EKF_u(idx,0) */
}
