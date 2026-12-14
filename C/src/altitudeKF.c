/* BEGIN Header */
/**
 ******************************************************************************
 * \file            altitudeKF.c
 * \author          Andrea Vivani
 * \brief           Kalman filter for altitude estimation
 ******************************************************************************
 * \copyright
 *
 * Copyright 2023 Andrea Vivani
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

#include "altitudeKF.h"
#include "basicMath.h"
#include "matrix.h"
#include "numMethods.h"
#include "string.h"

#if configENABLE_ALTITUDE_KF_ACC_HP_FILTER || (configALT_TOF_DRIVER != configTOF_DISABLE) || configENABLE_ALTITUDE_KF_GROUND_EFFECT_DETECTION
#include "IIRFilters.h"
#endif

/* MATLAB Code ---------------------------------------------------------------*/

/* MATLAB CODE for KF
 * T=1/200;
 * A=[1 T T^2/2 -T^2/2; 0 1 T -T; 0 0 1 0; 0 0 0 1];
 * B=[0 0;0 0; 1 0; 0 1];
 * C=[1 0 0 0; 0 0 1 0];
 * Q=[0.36 0; 0 0.05];
 * R=[100 0; 0 70]; %R=[15^2 0; 0 36];
 * Plant=ss(A,B,C,0,T,'inputname',{'v_acc_noise', 'v_acc_bias_noise'},'outputname',{'h','vAcc'},'statename',{'h','RoC','vAcc','v_acc_bias'});
 * [kalmf,L,P,M] = kalman(Plant,Q,R);
 * [L(:,1);L(:,2)]
 */

/* MATLAB CODE for KF with LIDAR
 * T=1/200;
 * A=[1 T T^2/2 -T^2/2; 0 1 T -T; 0 0 1 0; 0 0 0 1];
 * B=[0 0;0 0; 1 0; 0 1];
 * C=[1 0 0 0; 0 0 1 0; 0 1 0 0];
 * Q=[0.36 0; 0 0.05];
 * R=[100 0 0; 0 70 0; 0 0 80]; %R=[15^2 0 0; 0 80 0; 0 0 36];
 * Plant=ss(A,B,C,0,T,'inputname',{'v_acc_noise', 'v_acc_bias_noise'},'outputname',{'h','vAcc', 'RoC'},'statename',{'h','RoC','vAcc','v_acc_bias'});
 * [kalmf,L,P,M] = kalman(Plant,Q,R);
 * [L(:,1);L(:,3);L(:,3);L(:,2)]
 */

/* MATLAB CODE for KF with LIDAR and Velocity Down correction
 * T=1/200;
 * A=[1 T T^2/2 -T^2/2; 0 1 T -T; 0 0 1 0; 0 0 0 1];
 * B=[0 0;0 0; 1 0; 0 1];
 * C=[1 0 0 0; 0 0 1 0; 0 1 0 0; 0 1 0 0];
 * Q=[0.36 0; 0 0.05];
 * R=[100 0 0 0; 0 70 0 0; 0 0 80 0; 0 0 0 80];
 * Plant=ss(A,B,C,0,T,'inputname',{'v_acc_noise', 'v_acc_bias_noise'},'outputname',{'h','vAcc','RoC LIDAR','RoC EKF'},'statename',{'h','RoC','vAcc','v_acc_bias'});
 * [kalmf,L,P,M] = kalman(Plant,Q,R);
 * [L(:,1);L(:,2);L(:,3);L(:,4)]
 */

/* Macros --------------------------------------------------------------------*/
#if (configALT_TOF_DRIVER != configTOF_DISABLE) && configENABLE_ALTITUDE_KF_VELD_CORRECTION
#define configALTITUDE_KF_NMEAS 4U
#elif (configALT_TOF_DRIVER != configTOF_DISABLE) || configENABLE_ALTITUDE_KF_VELD_CORRECTION
#define configALTITUDE_KF_NMEAS 3U
#else
#define configALTITUDE_KF_NMEAS 2U
#endif

/* Private variables ---------------------------------------------------------*/
/* Gain matrix */
static matrix_t K;

#if configENABLE_ALTITUDE_KF_APPROX_ALTITUDE_CALCULATION
static float _alt0; /* Ground altitude ISA */
#else
static float _inv_pressZeroLevel; /* Ground pressure */
static float _alt_k1;
static float _alt_kpow; /* Altitude calculation coefficients */
#endif /* configENABLE_ALTITUDE_KF_APPROX_ALTITUDE_CALCULATION */

#if configENABLE_ALTITUDE_KF_ACC_HP_FILTER
static IIRFilterGeneric_t HPFilt_accD;
#endif

#if (configALT_TOF_DRIVER != configTOF_DISABLE)
static IIRFilterDerivative_t LIDAR_diff;
#endif

#if configENABLE_ALTITUDE_KF_GROUND_EFFECT_DETECTION
static IIRFilterDerivative_t baro_diff;
#endif

/* Private functions ---------------------------------------------------------*/
/* Calculate altitude in m from barometric pressure in hPa */
static float altitudeCalculation(float pressure) {

#if configENABLE_ALTITUDE_KF_APPROX_ALTITUDE_CALCULATION
    /* Approximated formula with ISA parameters (t_SL = 15°C, QNH = 101325 Pa) */
    int32_t RP;
    int32_t h0;
    int32_t hs0;
    int32_t HP1;
    int32_t HP2;
    int32_t RH;
    int16_t hs1;
    int16_t dP0;
    int8_t P0;

    RP = (int32_t)(pressure * 800.f);

    if (RP >= 824000) {
        P0 = 103;
        h0 = -138507;
        hs0 = -5252;
        hs1 = 311;
    } else if (RP >= 784000) {
        P0 = 98;
        h0 = 280531;
        hs0 = -5468;
        hs1 = 338;
    } else if (RP >= 744000) {
        P0 = 93;
        h0 = 717253;
        hs0 = -5704;
        hs1 = 370;
    } else if (RP >= 704000) {
        P0 = 88;
        h0 = 1173421;
        hs0 = -5964;
        hs1 = 407;
    } else if (RP >= 664000) {
        P0 = 83;
        h0 = 1651084;
        hs0 = -6252;
        hs1 = 450;
    } else if (RP >= 624000) {
        P0 = 78;
        h0 = 2152645;
        hs0 = -6573;
        hs1 = 501;
    } else if (RP >= 584000) {
        P0 = 73;
        h0 = 2680954;
        hs0 = -6934;
        hs1 = 560;
    } else if (RP >= 544000) {
        P0 = 68;
        h0 = 3239426;
        hs0 = -7342;
        hs1 = 632;
    } else if (RP >= 504000) {
        P0 = 63;
        h0 = 3832204;
        hs0 = -7808;
        hs1 = 719;
    } else if (RP >= 464000) {
        P0 = 58;
        h0 = 4464387;
        hs0 = -8345;
        hs1 = 826;
    } else if (RP >= 424000) {
        P0 = 53;
        h0 = 5142359;
        hs0 = -8972;
        hs1 = 960;
    } else if (RP >= 384000) {
        P0 = 48;
        h0 = 5874268;
        hs0 = -9714;
        hs1 = 1131;
    } else if (RP >= 344000) {
        P0 = 43;
        h0 = 6670762;
        hs0 = -10609;
        hs1 = 1354;
    } else if (RP >= 304000) {
        P0 = 38;
        h0 = 7546157;
        hs0 = -11711;
        hs1 = 1654;
    } else if (RP >= 264000) {
        P0 = 33;
        h0 = 8520395;
        hs0 = -13103;
        hs1 = 2072;
    } else {
        P0 = 28;
        h0 = 9622536;
        hs0 = -14926;
        hs1 = 2682;
    }

    dP0 = (int16_t)(RP - ((int32_t)P0 * 8000));
    /* cppcheck-suppress misra-c2012-10.1 ; deviation: intentional signed arithmetic right-shift (fixed-point) */
    HP1 = (hs0 * dP0) >> 1;
    /* cppcheck-suppress misra-c2012-10.1 ; deviation: intentional signed arithmetic right-shift (fixed-point) */
    /* cppcheck-suppress[misra-c2012-10.1,misra-c2012-10.6] ; deviation: intentional signed arithmetic fixed-point */
    HP2 = (((hs1 * dP0) >> 14) * dP0) >> 4;
    /* cppcheck-suppress misra-c2012-10.1 ; deviation: intentional signed arithmetic right-shift (fixed-point) */
    RH = ((HP1 + HP2) >> 8) + h0;

    return ((float)RH * 1e-3f) - _alt0;
#else
    /* Correct formula */
    return (_alt_k1 * (1.0f - powf((pressure * _inv_pressZeroLevel), _alt_kpow)));
#endif /* configENABLE_ALTITUDE_KF_APPROX_ALTITUDE_CALCULATION */
}

static float altitudeKFAccelDownCalc(axis3f_t accel, float b_az, axis3f_t angles) {
    float accD;
#if configENABLE_ALTITUDE_KF_USE_ACC_D_CORRECTION
    //transform accel_z into accel_D
    accD = (constG - (accel.x * SIN(angles.y)) + (accel.y * COS(angles.y) * SIN(angles.x)) + ((accel.z - b_az) * COS(angles.y) * COS(angles.x)));
#else
    accD = (constG + accel.z - b_az);
#endif

#if configENABLE_ALTITUDE_KF_ACC_HP_FILTER
    accD = IIRFilterProcess(&HPFilt_accD, accD);
#endif

    return DEADBAND(accD, configALTITUDE_KF_ACCEL_D_DEADBAND);
}

#if configENABLE_ALTITUDE_KF_VELD_CORRECTION
static float altitudeKFVelDownCalc(axis3f_t vel, axis3f_t angles) {
    float velD;
    //transform vel into vel_D
    velD = -vel.x * SIN(angles.y) + vel.y * COS(angles.y) * SIN(angles.x) + vel.z * COS(angles.y) * COS(angles.x);

    return velD;
}
#endif

/* Functions -----------------------------------------------------------------*/

void altitudeKF_init(altitudeState_t* altState, float pressGround, float tempGround) {
/* Initialize support variables for altitude calculation */
#if configENABLE_ALTITUDE_KF_APPROX_ALTITUDE_CALCULATION
    (void)tempGround;
    _alt0 = altitudeCalculation(pressGround);
#else
    _inv_pressZeroLevel = 1.0f / pressGround;
    _alt_k1 = tempGround / configALTITUDE_KF_CONST_TEMP_RATE;
    _alt_kpow = (configALTITUDE_KF_CONST_R * configALTITUDE_KF_CONST_TEMP_RATE) / (configALTITUDE_KF_CONST_M * constG);
#endif /* configENABLE_ALTITUDE_KF_APPROX_ALTITUDE_CALCULATION */

    /* Initialize state */
    altState->RoC = 0;
    altState->alt = 0;
    altState->vAcc = 0;
    altState->b_vAcc = 0;
    altState->_altPred = 0;
    altState->_RoCPred = 0;
    altState->_vAccPred = 0;

    /* Initialize downward acceleration high-pass filter */
#if configENABLE_ALTITUDE_KF_ACC_HP_FILTER
    IIRFilterInitHP(&HPFilt_accD, configALTITUDE_KF_ACCEL_HP_FREQ, configALTITUDE_KF_LOOP_TIME_S * 1e3f);
#endif

    /* Calculate Kalman filter gain */
    matrix_t A;
    matrix_t B;
    matrix_t C;
    /* matrix_t Q; */
    matrix_t Qe;
    matrix_t R;
    matrix_t P;
    matrix_t tmp1;
    matrix_t tmp2;
    matrix_t tmp3;
    matrix_t tmp4;

    /* Initialize matrices */
    (void)matrixInit(&A, 4, 4);
    (void)matrixInit(&B, 4, 2);
    (void)matrixInit(&C, configALTITUDE_KF_NMEAS, 4);
    /* matrixInit(&Q, 2, 2); */
    (void)matrixInit(&Qe, 4, 4);
    (void)matrixInit(&R, configALTITUDE_KF_NMEAS, configALTITUDE_KF_NMEAS);
    (void)matrixInit(&P, 4, 4);
    (void)matrixInit(&K, 4, configALTITUDE_KF_NMEAS);
    (void)matrixInit(&tmp1, 4, 4);
    (void)matrixInit(&tmp2, 4, configALTITUDE_KF_NMEAS);
    (void)matrixInit(&tmp3, configALTITUDE_KF_NMEAS, configALTITUDE_KF_NMEAS);
    (void)matrixInit(&tmp4, configALTITUDE_KF_NMEAS, configALTITUDE_KF_NMEAS);

    A.data[(0U * 4U) + 0U] = 1.0f;                                                                 /* A(0,0) [0] */
    A.data[(0U * 4U) + 1U] = configALTITUDE_KF_LOOP_TIME_S;                                        /* A(0,1) [1] */
    A.data[(0U * 4U) + 2U] = configALTITUDE_KF_LOOP_TIME_S * configALTITUDE_KF_LOOP_TIME_S * 0.5f; /* A(0,2) [2] */
    A.data[(0U * 4U) + 3U] = -A.data[(0U * 4U) + 2U];                                              /* A(0,3) [3], A(0,2) [2] */
    A.data[(1U * 4U) + 1U] = 1.0f;                                                                 /* A(1,1) [5] */
    A.data[(1U * 4U) + 2U] = configALTITUDE_KF_LOOP_TIME_S;                                        /* A(1,2) [6] */
    A.data[(1U * 4U) + 3U] = -configALTITUDE_KF_LOOP_TIME_S;                                       /* A(1,3) [7] */
    A.data[(2U * 4U) + 2U] = 1.0f;                                                                 /* A(2,2) [10] */
    A.data[(3U * 4U) + 3U] = 1.0f;                                                                 /* A(3,3) [15] */
    B.data[(2U * 2U) + 0U] = 1.0f;                                                                 /* B(2,0) [4] */
    B.data[(3U * 2U) + 1U] = 1.0f;                                                                 /* B(3,1) [7] */
    // ELEM(Q, 0, 0) = 0.36f;
    // ELEM(Q, 1, 1) = 0.05f;
    Qe.data[(2U * 4U) + 2U] = configALTITUDE_KF_AZ_STATE_NOISE * configALTITUDE_KF_LOOP_TIME_S;                    /* Qe(2,2) [10] */
    Qe.data[(3U * 4U) + 3U] = configALTITUDE_KF_B_AZ_NOISE * configALTITUDE_KF_LOOP_TIME_S;                        /* Qe(3,3) [15] */
    C.data[(0U * 4U) + 0U] = 1.0f;                                                                                 /* C(0,0) [0] */
    C.data[(1U * 4U) + 2U] = 1.0f;                                                                                 /* C(1,2) [6] */
    R.data[(0U * configALTITUDE_KF_NMEAS) + 0U] = configALTITUDE_KF_H_NOISE / configALTITUDE_KF_LOOP_TIME_S;       /* R(0,0) */
    R.data[(1U * configALTITUDE_KF_NMEAS) + 1U] = configALTITUDE_KF_AZ_MEAS_NOISE / configALTITUDE_KF_LOOP_TIME_S; /* R(1,1) */

#if (configALT_TOF_DRIVER != configTOF_DISABLE) && configENABLE_ALTITUDE_KF_VELD_CORRECTION
    C.data[(2U * 4U) + 1U] = 1.0f;                                                                               /* C(2,1) [9] */
    C.data[(3U * 4U) + 1U] = 1.0f;                                                                               /* C(3,1) [13] */
    R.data[(2U * configALTITUDE_KF_NMEAS) + 2U] = configALTITUDE_KF_LIDAR_NOISE / configALTITUDE_KF_LOOP_TIME_S; /* R(2,2) */
    R.data[(3U * configALTITUDE_KF_NMEAS) + 3U] = configALTITUDE_KF_VD_NOISE / configALTITUDE_KF_LOOP_TIME_S;    /* R(3,3) */
#elif (configALT_TOF_DRIVER != configTOF_DISABLE)
    C.data[(2U * 4U) + 1U] = 1.0f;                                                                               /* C(2,1) [9] */
    R.data[(2U * configALTITUDE_KF_NMEAS) + 2U] = configALTITUDE_KF_LIDAR_NOISE / configALTITUDE_KF_LOOP_TIME_S; /* R(2,2) */
#elif configENABLE_ALTITUDE_KF_VELD_CORRECTION
    C.data[(2U * 4U) + 1U] = 1.0f;                                                                            /* C(2,1) [9] */
    R.data[(2U * configALTITUDE_KF_NMEAS) + 2U] = configALTITUDE_KF_VD_NOISE / configALTITUDE_KF_LOOP_TIME_S; /* R(2,2) */
#endif

    matrixTrans(&A, &tmp1);
    matrixTrans(&C, &tmp2);
    //QuadProd(&B, &Q, &Qe);

    /* Calculate discrete-time Riccati equation solution */
    if (DARE(&tmp1, &tmp2, &Qe, &R, 1000, 1e-5f, &P) != UTILS_STATUS_SUCCESS) {
        while (1) {};
    }

    /* Calculation of K = A*P*C.'*inverse(C*H*C.'+R); */
    QuadProd(&C, &P, &tmp3);
    matrixAdd(&tmp3, &R, &tmp3);
    (void)matrixInversed_SPD(&tmp3, &tmp4);
    matrixMult(&A, &P, &tmp1);
    matrixMult_rhsT(&tmp1, &C, &tmp2);
    matrixMult(&tmp2, &tmp4, &K);

    /* Delete temporary matrices */
    (void)matrixDelete(&A);
    (void)matrixDelete(&B);
    (void)matrixDelete(&C);
    //matrixDelete(&Q);
    (void)matrixDelete(&Qe);
    (void)matrixDelete(&R);
    (void)matrixDelete(&P);
    (void)matrixDelete(&tmp1);
    (void)matrixDelete(&tmp2);
    (void)matrixDelete(&tmp3);
    (void)matrixDelete(&tmp4);

    return;
}

void altitudeKF_prediction(altitudeState_t* altState) {
    /* Predict state */
    altState->alt += (configALTITUDE_KF_LOOP_TIME_S * altState->RoC)
                     + (((0.5f * configALTITUDE_KF_LOOP_TIME_S) * configALTITUDE_KF_LOOP_TIME_S) * (altState->vAcc - altState->b_vAcc));

    altState->RoC += configALTITUDE_KF_LOOP_TIME_S * (altState->vAcc - altState->b_vAcc);

    /* Copy entire state to buffer variables */
    altState->_altPred = altState->alt;
    altState->_RoCPred = altState->RoC;
    altState->_vAccPred = altState->vAcc;

    return;
}

void altitudeKF_updateAccel(altitudeState_t* altState, axis3f_t accel, float b_az, axis3f_t angles) {

    /* Calculate downwards acceleration */
    float accelDown = altitudeKFAccelDownCalc(accel, b_az, angles);

    /* Calculate delta measures */
    float delta_accelDown = accelDown + altState->_vAccPred;

    /* Correct with accelerometer only if measured value is within allowed range */
    if (fabsf(accelDown) > configALTITUDE_KF_MAX_ACCEL_DOWN) {
        delta_accelDown = 0.0f;
    }

    /* Apply correction */
    altState->alt -= K.data[(0U * configALTITUDE_KF_NMEAS) + 1U] * delta_accelDown;    /* K(0,1) */
    altState->RoC -= K.data[(1U * configALTITUDE_KF_NMEAS) + 1U] * delta_accelDown;    /* K(1,1) */
    altState->vAcc -= K.data[(2U * configALTITUDE_KF_NMEAS) + 1U] * delta_accelDown;   /* K(2,1) */
    altState->b_vAcc -= K.data[(3U * configALTITUDE_KF_NMEAS) + 1U] * delta_accelDown; /* K(3,1) */

    return;
}

void altitudeKF_updateBaro(altitudeState_t* altState, float press, float dt_s) {

    /* Calculate baro altitude*/
    float baroAlt = altitudeCalculation(press);

    /* Calculate delta measures, adjusting it for the different update time (approximated) */
    float delta_baroAltitude = (baroAlt - altState->_altPred);

#if configENABLE_ALTITUDE_KF_GROUND_EFFECT_DETECTION
    static uint8_t isDerivativeInitialized = 0U;
    if (!isDerivativeInitialized) {
        /* Initialize derivative calculation for barometer vertical speed estimation */
        IIRFilterDerivativeInit(&baro_diff, configALTITUDE_KF_BARO_DIFF_ND, dt_s * 1e3f);
        isDerivativeInitialized = 1U;
    }
    static uint8_t groundEffectCounter = 0U;
    float abs_baroRoC = fabsf(IIRFilterDerivativeProcess(&baro_diff, baroAlt));

    /* Detect ground effect based on baro RoC */
    if ((abs_baroRoC > configALTITUDE_KF_MAX_BARO_ROC) && (groundEffectCounter < (uint8_t)configALTITUDE_KF_GND_EFF_COUNT_MAX)) {
        groundEffectCounter += (uint8_t)configALTITUDE_KF_GND_EFF_INCR;
        if (groundEffectCounter > (uint8_t)configALTITUDE_KF_GND_EFF_COUNT_MAX) {
            groundEffectCounter = configALTITUDE_KF_GND_EFF_COUNT_MAX;
        }
    } else if ((abs_baroRoC < configALTITUDE_KF_THRESHOLD_BARO_ROC) && (groundEffectCounter > 0U)) {
        groundEffectCounter--;
    } else {
        /* No action required */
    }

    /* Apply progressive barometer correction reduction */
    delta_baroAltitude *= (1.0f - (float)groundEffectCounter / (float)configALTITUDE_KF_GND_EFF_COUNT_MAX);
#endif /* configENABLE_ALTITUDE_KF_GROUND_EFFECT_DETECTION */

    /* Apply correction */
    delta_baroAltitude *= dt_s / configALTITUDE_KF_LOOP_TIME_S;                           /* Adjust for different update time (approximated) */
    altState->alt += K.data[(0U * configALTITUDE_KF_NMEAS) + 0U] * delta_baroAltitude;    /* K(0,0) */
    altState->RoC += K.data[(1U * configALTITUDE_KF_NMEAS) + 0U] * delta_baroAltitude;    /* K(1,0) */
    altState->vAcc += K.data[(2U * configALTITUDE_KF_NMEAS) + 0U] * delta_baroAltitude;   /* K(2,0) */
    altState->b_vAcc += K.data[(3U * configALTITUDE_KF_NMEAS) + 0U] * delta_baroAltitude; /* K(3,0) */

    return;
}

#if (configALT_TOF_DRIVER != configTOF_DISABLE)
void altitudeKF_updateLIDAR(altitudeState_t* altState, float ToFAlt, float dt_s) {
    static uint8_t isDerivativeInitialized = 0;
    if (!isDerivativeInitialized) {
        /* Initialize derivative calculation for vertical speed estimation */
        IIRFilterDerivativeInit(&LIDAR_diff, configALTITUDE_KF_LIDAR_DIFF_ND, dt_s * 1e3f);
        isDerivativeInitialized = 1;
    }

    /* Differentiate LIDAR reading to obtain vertical speed */
    (void)IIRFilterDerivativeProcess(&LIDAR_diff, ToFAlt);

    /* Correct with LIDAR only if calculated rate of climb is within allowed range */
    if ((fabsf(LIDAR_diff.output) <= configALTITUDE_KF_MAX_LIDAR_ROC)) {
        float delta_LIDARRoC = (LIDAR_diff.output - altState->_RoCPred) * (dt_s / configALTITUDE_KF_LOOP_TIME_S);
        altState->alt += K.data[(0U * configALTITUDE_KF_NMEAS) + 2U] * delta_LIDARRoC;    /* K(0,2) */
        altState->RoC += K.data[(1U * configALTITUDE_KF_NMEAS) + 2U] * delta_LIDARRoC;    /* K(1,2) */
        altState->vAcc += K.data[(2U * configALTITUDE_KF_NMEAS) + 2U] * delta_LIDARRoC;   /* K(2,2) */
        altState->b_vAcc += K.data[(3U * configALTITUDE_KF_NMEAS) + 2U] * delta_LIDARRoC; /* K(3,2) */
    }
}
#endif

#if configENABLE_ALTITUDE_KF_VELD_CORRECTION
void altitudeKF_updateVelD(altitudeState_t* altState, axis3f_t velocities, axis3f_t angles, float dt_s) {
    float delta_velD = (altitudeKFVelDownCalc(velocities, angles) + altState->_RoCPred) * dt_s / configALTITUDE_KF_LOOP_TIME_S;
    altState->alt -= K.data[(0U * configALTITUDE_KF_NMEAS) + (configALTITUDE_KF_NMEAS - 1)] * delta_velD;    /* K(0,configALTITUDE_KF_NMEAS - 1) */
    altState->RoC -= K.data[(1U * configALTITUDE_KF_NMEAS) + (configALTITUDE_KF_NMEAS - 1)] * delta_velD;    /* K(1,configALTITUDE_KF_NMEAS - 1) */
    altState->vAcc -= K.data[(2U * configALTITUDE_KF_NMEAS) + (configALTITUDE_KF_NMEAS - 1)] * delta_velD;   /* K(2,configALTITUDE_KF_NMEAS - 1) */
    altState->b_vAcc -= K.data[(3U * configALTITUDE_KF_NMEAS) + (configALTITUDE_KF_NMEAS - 1)] * delta_velD; /* K(3,configALTITUDE_KF_NMEAS - 1) */
}
#endif

void altitudeKF_setGround(float pressGround, float tempGround) {
#if configENABLE_ALTITUDE_KF_APPROX_ALTITUDE_CALCULATION
    (void)tempGround;
    _alt0 = altitudeCalculation(pressGround);
#else
    _inv_pressZeroLevel = 1.0f / pressGround;
    _alt_k1 = tempGround / configALTITUDE_KF_CONST_TEMP_RATE;
    _alt_kpow = (configALTITUDE_KF_CONST_R * configALTITUDE_KF_CONST_TEMP_RATE) / (configALTITUDE_KF_CONST_M * constG);
#endif /* configENABLE_ALTITUDE_KF_APPROX_ALTITUDE_CALCULATION */

/* Initialize barometer derivative filter */
#if configENABLE_ALTITUDE_KF_GROUND_EFFECT_DETECTION
    IIRFilterDerivativeReset(&baro_diff);
#endif
}

void altitudeKF_reset(altitudeState_t* altState) {

    /* Initialize state */
    altState->RoC = 0;
    altState->alt = 0;
    altState->vAcc = 0;
    altState->b_vAcc = 0;
    altState->_altPred = 0;
    altState->_RoCPred = 0;
    altState->_vAccPred = 0;

    /* Initialize accelerometer HP filter */
#if configENABLE_ALTITUDE_KF_ACC_HP_FILTER
    IIRFilterReset(&HPFilt_accD);
#endif

    /* Initialize LIDAR derivative filter */
#if (configALT_TOF_DRIVER != configTOF_DISABLE)
    IIRFilterDerivativeReset(&LIDAR_diff);
#endif

/* Initialize barometer derivative filter */
#if configENABLE_ALTITUDE_KF_GROUND_EFFECT_DETECTION
    IIRFilterDerivativeReset(&baro_diff);
#endif
}
