# Changelog

## v3.3.0

**Improvements:**
- Replaced the approximated altitude calculation branch with coefficient lookup tables
- Refactored estimators to use direct matrix indexing instead of matrix macros
- Changed 2x2 and 3x3 matrix inversions in the estimators to use closed-form SPD variants

**Bugfix:**
- Fixed the ground altitude reference during initialization and update

## v3.2.0

**Breaking changes:**
- Changed `altitudeKF` feature-enable configuration names
- Changed `configUSE_ALT_TOF` to `configALT_TOF_DRIVER`

**Improvements:**
- Added configurable NIS gates to `AHRS_EKF` and `IMU_EKF`
- Changed matrix inversion in `AHRS_EKF` and `IMU_EKF` to use a faster and more robust SPD variant

**Bugfix:**
- Fixed the `IMU_EKF_updateVelD` equation

## v3.1.0

**Improvements:**
- Improved MISRA compliance
  
**Bugfix:**
- Bugfix to quaternion-based filters

## v3.0.0

**Breaking changes:**
- Changed `IMU_EKF` and `AHRS_EKF` accelerometer correction API

**Improvements:**
- Improved EKF models behind `IMU_EKF` and `AHRS_EKF`
- Changed mathematical constants used to align with `v1.25.0` of `ADV-Utils`

**Bugfix:**
- Fixed some bugs in `IMU_EKF` and `AHRS_EKF`

## v2.0.0

**Breaking changes:**
- Changed `altitudeKF` API with new methods for barometer and accelerometer correction
- Changed `altitudeKF` API reset method

**New features:**
 - Added `AHRS_VQF` with an implementation of VQF IMU/AHRS filters
 - Added `altitudeKF_setGround` method to `altitudeKF` to set ground values

**Improvements:**
- Removed accelerometer offset correction from attitude estimators as it must be performed before passing the data
- Removed ToF data validity checks from `altitudeKF` as they must be performed before passing the data
- Removed ToF attitude correction from `altitudeKF` as it must be performed before passing the data
- Moved derivative filters initialization within update functions in `altitudeKF` to account for dedicated update times
- Added velocity X and Y dedicated loop time definition to IMU EKF and AHRS EKF
- Changed naming of update timing constants in `AHRS_EKF`
- Added AHRS_EKF velocity measurement noise configuration functions in `AHRS_EKF`

## v1.3.2

**Bugfix:**
- Fixed `altitudeKF` noises discretization logic
- Formatting fix in `altitudeKF`

## v1.3.1

**Bugfix:**
- Corrected a bug in `altitudeKF` LIDAR correction by adding a missing `fasbf`

## v1.3.0

**New features:**
- Added Kalman filter gain calculation during initialization to `altitudeKF`, using the `DARE` function from ADV-Utils v1.13.0
- Added ground effect detection and correction to `altitudeKF` by defining `configALTITUDE_KF_DETECT_GROUND_EFFECT`

## v1.2.3

**Bugfix:**
- Added a missing _#endif_ in `altitudeKF`
- Fixed naming of filter gains

## v1.2.2

**Bugfix:**
- Corrected `altitudeKF` MATLAB code to show gain L instead of M
- Corrected `altitudeKF` functions to always use predicted value when multiple corrections are occurring

## v1.2.1

**Improvements:**
- Removed faster math defines as already included in `basicMath` from ADVUtils
- Changed filter initialization in `altitudeKF` to use the new `IIRFilterInitHP` method

**Bugfix:**
- Removed remaining calls to `fastInvSqrt`

## v1.2.0

**Improvements:**
- Added possibility of using approximate altitude calculation based on ISA conditions (t_SL = 15°C, QNH = 101325 Pa) to `altitudeKF` by defining `configALTITUDE_KF_USE_APPROX_ALTITUDE` 

## v1.1.1

**Improvements:**
- Added possibility of using faster math functions also to `IMU_quaternionST`
- Added accelerometer offset correction also to `IMU_quaternionST`
- Other minor improvements to `IMU_quaternionST`

## v1.1.0

**New Features:**
- Added possibility of using faster math functions by adding `USE_FAST_MATH` to compile definitions, swapping all `sinf`, `cosf` and `sqrtf` occurrences with faster variants `fastSin`, `fastCos`, `fastSqrt` and `fastInvSqrt` from `basicMath`

## v1.0.6

**Bugfix:**
- Typo correction in `altitudeKF.c` that was stopping compilation on case-sensitive filesystems

## v1.0.5

**Bugfix:**
- Fixed yaw calculation logic in `AHRS_EKF.c` so that now it always returns a value from 0 to 2 * pi
- Fixed sensors and axes orientation in`AHRS_Madgwick` and `IMU_Madgwick`
- Fixed GitHub action

## v1.0.4

**Bugfix:**
- Changed yaw calculation logic in `AHRS_EKF.c` so that now it is always returned from 0 to pi

## v1.0.3

**Bugfix:**
- Fixed a bug in `AHRS_EKF.c`

## v1.0.2

**Improvements:**
- Removed useless comment in `IMU_EKF.h`

## v1.0.1

**Improvements:**
- Minor improvement in `IMU_Madgwick` and `AHRS_Madgwick`

## v1.0.0

- Initial release