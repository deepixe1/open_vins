/*
 * OpenVINS: An Open Platform for Visual-Inertial Research
 * Copyright (C) 2018-2023 Patrick Geneva
 * Copyright (C) 2018-2023 Guoquan Huang
 * Copyright (C) 2018-2023 OpenVINS Contributors
 * Copyright (C) 2018-2019 Kevin Eckenhoff
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include "UpdaterZeroVelocity.h"

#include <algorithm>

#include "UpdaterHelper.h"

#include "feat/FeatureDatabase.h"
#include "feat/FeatureHelper.h"
#include "state/Propagator.h"
#include "state/State.h"
#include "state/StateHelper.h"
#include "utils/colors.h"
#include "utils/print.h"
#include "utils/quat_ops.h"

#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/math/distributions/chi_squared.hpp>

using namespace ov_core;
using namespace ov_type;
using namespace ov_msckf;

UpdaterZeroVelocity::UpdaterZeroVelocity(UpdaterOptions &options, NoiseManager &noises, std::shared_ptr<ov_core::FeatureDatabase> db,
                                         std::shared_ptr<Propagator> prop, double gravity_mag, double zupt_max_velocity,
                                         double zupt_noise_multiplier, double zupt_max_disparity, double zupt_stationary_duration)
    : _options(options), _noises(noises), _db(db), _prop(prop), _zupt_max_velocity(zupt_max_velocity),
      _zupt_noise_multiplier(zupt_noise_multiplier), _zupt_max_disparity(zupt_max_disparity),
      _zupt_stationary_duration(zupt_stationary_duration) {

  // Gravity
  _gravity << 0.0, 0.0, gravity_mag;

  // Save our raw pixel noise squared
  _noises.sigma_w_2 = std::pow(_noises.sigma_w, 2);
  _noises.sigma_a_2 = std::pow(_noises.sigma_a, 2);
  _noises.sigma_wb_2 = std::pow(_noises.sigma_wb, 2);
  _noises.sigma_ab_2 = std::pow(_noises.sigma_ab, 2);

  // Initialize the chi squared test table with confidence level 0.95
  // https://github.com/KumarRobotics/msckf_vio/blob/050c50defa5a7fd9a04c1eed5687b405f02919b5/src/msckf_vio.cpp#L215-L221
  for (int i = 1; i < 1000; i++) {
    boost::math::chi_squared chi_squared_dist(i);
    chi_squared_table[i] = boost::math::quantile(chi_squared_dist, 0.95);
  }
}

bool UpdaterZeroVelocity::detect_stationary(std::shared_ptr<State> state, double timestamp, const std::vector<ImuData> &imu_recent) {
  const double previous = state->_timestamp;
  const double interval = timestamp - previous;
  const double gravity = _gravity.norm();
  const Eigen::Vector3d bg = state->_imu->bias_g();
  // Reject impact and rotation from IMU samples using bias-compensated gyro and raw acceleration magnitude.
  const double imu_span = imu_recent.back().timestamp - imu_recent.front().timestamp;
  if (interval <= 0.0 || interval > 0.15 || imu_span < 0.9 * interval ||
      std::any_of(imu_recent.begin(), imu_recent.end(), [gravity, &bg](const ImuData &sample) {
        return !(sample.am.norm() < 2.0 * gravity && (sample.wm - bg).norm() < 0.3);
      })) {
    initialized_stationary.store(false, std::memory_order_release);
    stationary_since = -1.0;
    return false;
  }

  Eigen::Vector3d mean_acceleration = Eigen::Vector3d::Zero();
  Eigen::Vector3d mean_angular_velocity = Eigen::Vector3d::Zero();
  for (size_t i = 1; i < imu_recent.size(); ++i) {
    const auto &start = imu_recent[i - 1];
    const auto &end = imu_recent[i];
    const double dt = end.timestamp - start.timestamp;
    mean_acceleration += 0.5 * dt * (start.am + end.am);
    mean_angular_velocity += 0.5 * dt * ((start.wm - bg) + (end.wm - bg));
  }
  const auto small_disparity = [&](double start) {
    double mean, stddev;
    int tracks;
    FeatureHelper::compute_disparity(_db, start, timestamp, mean, stddev, tracks);
    return tracks > 20 && mean < _zupt_max_disparity;
  };
  if (!(std::abs(mean_acceleration.norm() / imu_span - gravity) < 0.75 &&
        mean_angular_velocity.norm() / imu_span < 0.035 && small_disparity(previous))) {
    initialized_stationary.store(false, std::memory_order_release);
    stationary_since = -1.0;
    return false;
  }

  // Static initialization already verified stationarity over the init window, so engage ZUPT immediately.
  if (initialized_stationary.exchange(false, std::memory_order_acq_rel)) {
    stationary_since = timestamp;
    return true;
  }

  if (stationary_since < 0.0) {
    stationary_since = previous;
  }
  if (timestamp - stationary_since < _zupt_stationary_duration) {
    return last_zupt_count > 0;
  }
  // Check a longer baseline both on entry and while stationary to catch slow, sustained motion.
  const bool stationary = small_disparity(stationary_since);
  if (!stationary) {
    stationary_since = -1.0;
    return false;
  }
  if (last_zupt_count > 0 && state->_clones_IMU.find(stationary_since) == state->_clones_IMU.end()) {
    _db->cleanup_measurements_exact(stationary_since);
  }
  stationary_since = timestamp;
  return true;
}

bool UpdaterZeroVelocity::try_update(std::shared_ptr<State> state, double timestamp) {

  // Return if the state is already at the desired time
  if (state->_timestamp == timestamp) {
    last_zupt_state_timestamp = 0.0;
    return false;
  }

  // Set the last time offset value if we have just started the system up
  if (!have_last_prop_time_offset) {
    last_prop_time_offset = state->_calib_dt_CAMtoIMU->value()(0);
    have_last_prop_time_offset = true;
  }

  // assert that the time we are requesting is in the future
  // assert(timestamp > state->_timestamp);

  // Get what our IMU-camera offset should be (t_imu = t_cam + calib_dt)
  double t_off_new = state->_calib_dt_CAMtoIMU->value()(0);

  // First lets construct an IMU vector of measurements we need
  // double time0 = state->_timestamp+t_off_new;
  double time0 = state->_timestamp + last_prop_time_offset;
  double time1 = timestamp + t_off_new;

  // Select bounding inertial measurements
  std::vector<ov_core::ImuData> imu_recent;
  {
    std::lock_guard<std::mutex> lck(imu_data_mtx);
    if (imu_data.empty()) {
      last_zupt_state_timestamp = 0.0;
      return false;
    }
    imu_recent = Propagator::select_imu_readings(imu_data, time0, time1);
  }

  // Move forward in time
  last_prop_time_offset = t_off_new;

  // Check that we have at least one measurement to propagate with
  if (imu_recent.size() < 2) {
    PRINT_WARNING(RED "[ZUPT]: There are no IMU data to check for zero velocity with!!\n" RESET);
    last_zupt_state_timestamp = 0.0;
    last_zupt_count = 0;
    initialized_stationary.store(false, std::memory_order_release);
    stationary_since = -1.0;
    return false;
  }

  const bool explicit_velocity_update = _zupt_stationary_duration > 0.0;
  if (explicit_velocity_update && !detect_stationary(state, timestamp, imu_recent)) {
    last_zupt_state_timestamp = 0.0;
    last_zupt_count = 0;
    return false;
  }

  // If we should integrate the acceleration and say the velocity should be zero
  // Also if we should still inflate the bias based on their random walk noises
  bool integrated_accel_constraint = false; // untested
  bool model_time_varying_bias = true;
  bool override_with_disparity_check = true;
  bool explicitly_enforce_zero_motion = false;

  // Order of our Jacobian
  std::vector<std::shared_ptr<Type>> Hx_order;
  Hx_order.push_back(state->_imu->q());
  Hx_order.push_back(state->_imu->bg());
  Hx_order.push_back(state->_imu->ba());
  if (integrated_accel_constraint) {
    Hx_order.push_back(state->_imu->v());
  }

  // Large final matrices used for update (we will compress these)
  int h_size = (integrated_accel_constraint) ? 12 : 9;
  int m_size = 6 * ((int)imu_recent.size() - 1);
  Eigen::MatrixXd H = Eigen::MatrixXd::Zero(m_size, h_size);
  Eigen::VectorXd res = Eigen::VectorXd::Zero(m_size);

  // IMU intrinsic calibration estimates (static)
  Eigen::Matrix3d Dw = State::Dm(state->_options.imu_model, state->_calib_imu_dw->value());
  Eigen::Matrix3d Da = State::Dm(state->_options.imu_model, state->_calib_imu_da->value());
  Eigen::Matrix3d Tg = State::Tg(state->_calib_imu_tg->value());

  // Loop through all our IMU and construct the residual and Jacobian
  // TODO: should add jacobians here in respect to IMU intrinsics!!
  // State order is: [q_GtoI, bg, ba, v_IinG]
  // Measurement order is: [w_true = 0, a_true = 0 or v_k+1 = 0]
  // w_true = w_m - bw - nw
  // a_true = a_m - ba - R*g - na
  // v_true = v_k - g*dt + R^T*(a_m - ba - na)*dt
  double dt_summed = 0;
  for (size_t i = 0; i < imu_recent.size() - 1; i++) {

    // Precomputed values
    double dt = imu_recent.at(i + 1).timestamp - imu_recent.at(i).timestamp;
    Eigen::Vector3d a_hat = state->_calib_imu_ACCtoIMU->Rot() * Da * (imu_recent.at(i).am - state->_imu->bias_a());
    Eigen::Vector3d w_hat = state->_calib_imu_GYROtoIMU->Rot() * Dw * (imu_recent.at(i).wm - state->_imu->bias_g() - Tg * a_hat);

    // Measurement noise (convert from continuous to discrete)
    // NOTE: The dt time might be different if we have "cut" any imu measurements
    // NOTE: We are performing "whittening" thus, we will decompose R_meas^-1 = L*L^t
    // NOTE: This is then multiplied to the residual and Jacobian (equivalent to just updating with R_meas)
    // NOTE: See Maybeck Stochastic Models, Estimation, and Control Vol. 1 Equations (7-21a)-(7-21c)
    double w_omega = std::sqrt(dt) / _noises.sigma_w;
    double w_accel = std::sqrt(dt) / _noises.sigma_a;
    double w_accel_v = 1.0 / (std::sqrt(dt) * _noises.sigma_a);

    // Measurement residual (true value is zero)
    res.block(6 * i + 0, 0, 3, 1) = -w_omega * w_hat;
    if (!integrated_accel_constraint) {
      res.block(6 * i + 3, 0, 3, 1) = -w_accel * (a_hat - state->_imu->Rot() * _gravity);
    } else {
      res.block(6 * i + 3, 0, 3, 1) = -w_accel_v * (state->_imu->vel() - _gravity * dt + state->_imu->Rot().transpose() * a_hat * dt);
    }

    // Measurement Jacobian
    Eigen::Matrix3d R_GtoI_jacob = (state->_options.do_fej) ? state->_imu->Rot_fej() : state->_imu->Rot();
    H.block(6 * i + 0, 3, 3, 3) = -w_omega * Eigen::Matrix3d::Identity();
    if (!integrated_accel_constraint) {
      H.block(6 * i + 3, 0, 3, 3) = -w_accel * skew_x(R_GtoI_jacob * _gravity);
      H.block(6 * i + 3, 6, 3, 3) = -w_accel * Eigen::Matrix3d::Identity();
    } else {
      H.block(6 * i + 3, 0, 3, 3) = -w_accel_v * R_GtoI_jacob.transpose() * skew_x(a_hat) * dt;
      H.block(6 * i + 3, 6, 3, 3) = -w_accel_v * R_GtoI_jacob.transpose() * dt;
      H.block(6 * i + 3, 9, 3, 3) = w_accel_v * Eigen::Matrix3d::Identity();
    }
    dt_summed += dt;
  }

  // Compress the system (we should be over determined)
  UpdaterHelper::measurement_compress_inplace(H, res);
  if (H.rows() < 1) {
    return false;
  }

  // Multiply our noise matrix by a fixed amount
  // We typically need to treat the IMU as being "worst" to detect / not become overconfident
  Eigen::MatrixXd R = _zupt_noise_multiplier * Eigen::MatrixXd::Identity(res.rows(), res.rows());

  // Next propagate the biases forward in time
  // NOTE: G*Qd*G^t = dt*Qd*dt = dt*(1/dt*Qc)*dt = dt*Qc
  Eigen::MatrixXd Q_bias = Eigen::MatrixXd::Identity(6, 6);
  Q_bias.block(0, 0, 3, 3) *= dt_summed * _noises.sigma_wb_2;
  Q_bias.block(3, 3, 3, 3) *= dt_summed * _noises.sigma_ab_2;

  if (!explicit_velocity_update) {
    // Chi2 distance check
    // NOTE: we also append the propagation we "would do before the update" if this was to be accepted (just the bias evolution)
    // NOTE: we don't propagate first since if we fail the chi2 then we just want to return and do normal logic
    Eigen::MatrixXd P_marg = StateHelper::get_marginal_covariance(state, Hx_order);
    if (model_time_varying_bias) {
      P_marg.block(3, 3, 6, 6) += Q_bias;
    }
    Eigen::MatrixXd S = H * P_marg * H.transpose() + R;
    double chi2 = res.dot(S.llt().solve(res));

    // Get our threshold (we precompute up to 1000 but handle the case that it is more)
    double chi2_check;
    if (res.rows() < 1000) {
      chi2_check = chi_squared_table[res.rows()];
    } else {
      boost::math::chi_squared chi_squared_dist(res.rows());
      chi2_check = boost::math::quantile(chi_squared_dist, 0.95);
      PRINT_WARNING(YELLOW "[ZUPT]: chi2_check over the residual limit - %d\n" RESET, (int)res.rows());
    }

    // Check if the image disparity
    bool disparity_passed = false;
    if (override_with_disparity_check) {

      // Get the disparity statistics from this image to the previous
      double time0_cam = state->_timestamp;
      double time1_cam = timestamp;
      int num_features = 0;
      double disp_avg = 0.0;
      double disp_var = 0.0;
      FeatureHelper::compute_disparity(_db, time0_cam, time1_cam, disp_avg, disp_var, num_features);

      // Check if this disparity is enough to be classified as moving
      disparity_passed = (disp_avg < _zupt_max_disparity && num_features > 20);
      if (disparity_passed) {
        PRINT_INFO(CYAN "[ZUPT]: passed disparity (%.3f < %.3f, %d features)\n" RESET, disp_avg, _zupt_max_disparity, (int)num_features);
      } else {
        PRINT_DEBUG(YELLOW "[ZUPT]: failed disparity (%.3f > %.3f, %d features)\n" RESET, disp_avg, _zupt_max_disparity, (int)num_features);
      }
    }

    // Check if we are currently zero velocity
    // We need to pass the chi2 and not be above our velocity threshold
    if (!disparity_passed && (chi2 > _options.chi2_multipler * chi2_check || state->_imu->vel().norm() > _zupt_max_velocity)) {
      last_zupt_state_timestamp = 0.0;
      last_zupt_count = 0;
      PRINT_DEBUG(YELLOW "[ZUPT]: rejected |v_IinG| = %.3f (chi2 %.3f > %.3f)\n" RESET, state->_imu->vel().norm(), chi2,
                  _options.chi2_multipler * chi2_check);
      return false;
    }
    PRINT_INFO(CYAN "[ZUPT]: accepted |v_IinG| = %.3f (chi2 %.3f < %.3f)\n" RESET, state->_imu->vel().norm(), chi2,
               _options.chi2_multipler * chi2_check);
  } else if (last_zupt_count == 0) {
    PRINT_INFO(CYAN "[ZUPT]: stationary at %.6f, fusing zero velocity (prior |v| = %.3f m/s)\n" RESET, timestamp,
               state->_imu->vel().norm());
  }

  // Do our update, only do this update if we have previously detected
  // If we have succeeded, then we should remove the current timestamp feature tracks
  // This is because we will not clone at this timestep and instead do our zero velocity update
  // NOTE: We want to keep the tracks from the second time we have called the zv-upt since this won't have a clone
  // NOTE: All future times after the second call to this function will also *not* have a clone, so we can remove those
  if (last_zupt_count >= 2 && (!explicit_velocity_update || last_zupt_state_timestamp != stationary_since)) {
    _db->cleanup_measurements_exact(last_zupt_state_timestamp);
  }

  // Else we are good, update the system
  // 1) update with our IMU measurements directly
  // 2) propagate and then explicitly say that our ori, pos, and vel should be zero
  if (!explicitly_enforce_zero_motion) {

    // Next propagate the biases forward in time
    // NOTE: G*Qd*G^t = dt*Qd*dt = dt*Qc
    if (model_time_varying_bias) {
      Eigen::MatrixXd Phi_bias = Eigen::MatrixXd::Identity(6, 6);
      std::vector<std::shared_ptr<Type>> Phi_order;
      Phi_order.push_back(state->_imu->bg());
      Phi_order.push_back(state->_imu->ba());
      StateHelper::EKFPropagation(state, Phi_order, Phi_order, Phi_bias, Q_bias);
    }

    // Finally move the state time forward
    if (!explicit_velocity_update) {
      StateHelper::EKFUpdate(state, Hx_order, H, res, R);
    } else {
      constexpr double velocity_std = 0.05; // m/s for smooth multi-frame convergence
      constexpr double max_coupled_velocity = 0.25; // m/s
      constexpr double max_coupled_pos_jump = 0.03; // m
      constexpr double chi2_v_thresh = 11.345; // 3-DOF 99% chi-squared quantile

      // Guard the IMU zero-motion update ({q, bg, ba}) against large cross-covariance position jumps.
      std::vector<std::shared_ptr<Type>> ph_order;
      ph_order.reserve(1 + Hx_order.size());
      ph_order.push_back(state->_imu->p());
      ph_order.insert(ph_order.end(), Hx_order.begin(), Hx_order.end());
      const Eigen::MatrixXd P_ph_marg = StateHelper::get_marginal_covariance(state, ph_order);
      const Eigen::MatrixXd P_p_h = P_ph_marg.block(0, 3, 3, H.cols());
      const Eigen::MatrixXd P_hh = P_ph_marg.block(3, 3, H.cols(), H.cols());
      const Eigen::MatrixXd S_imu = H * P_hh * H.transpose() + R;
      const Eigen::Vector3d predicted_dp_imu = P_p_h * H.transpose() * S_imu.llt().solve(res);
      if (state->_imu->vel().norm() <= max_coupled_velocity && predicted_dp_imu.norm() <= max_coupled_pos_jump) {
        StateHelper::EKFUpdate(state, Hx_order, H, res, R);
      } else {
        StateHelper::EKFUpdateDecoupled(state, Hx_order, H, res, R);
      }

      // Guard the explicit zero-velocity update ({v}) against large velocity drift or position jumps.
      const Eigen::Matrix3d velocity_covariance = velocity_std * velocity_std * Eigen::Matrix3d::Identity();
      const Eigen::Vector3d v_res = -state->_imu->vel();
      const double prior_v = v_res.norm();
      const Eigen::MatrixXd P_pv_marg = StateHelper::get_marginal_covariance(state, {state->_imu->p(), state->_imu->v()});
      const Eigen::Matrix3d P_pv = P_pv_marg.block<3, 3>(0, 3);
      const Eigen::Matrix3d P_vv = P_pv_marg.block<3, 3>(3, 3);
      const Eigen::Matrix3d S_v = P_vv + velocity_covariance;
      const Eigen::Vector3d S_v_inv_res = S_v.llt().solve(v_res);
      const Eigen::Vector3d predicted_dp = P_pv * S_v_inv_res;
      const double chi2_v = v_res.dot(S_v_inv_res);

      if (prior_v <= max_coupled_velocity && predicted_dp.norm() <= max_coupled_pos_jump && chi2_v <= chi2_v_thresh) {
        StateHelper::EKFUpdate(state, {state->_imu->v()}, Eigen::Matrix3d::Identity(), v_res, velocity_covariance);
      } else {
        PRINT_WARNING(YELLOW "[ZUPT]: decoupled velocity update (prior |v|=%.3f m/s, pred |dp|=%.3f m, chi2=%.1f)\n" RESET, prior_v,
                      predicted_dp.norm(), chi2_v);
        const double inflate_diag = (chi2_v > chi2_v_thresh) ? (velocity_std * velocity_std) : 0.0;
        StateHelper::EKFUpdateDecoupled(state, {state->_imu->v()}, Eigen::Matrix3d::Identity(), v_res, velocity_covariance, inflate_diag);
      }
    }
    state->_timestamp = timestamp;

  } else {

    // Propagate the state forward in time
    double time0_cam = last_zupt_state_timestamp;
    double time1_cam = timestamp;
    _prop->propagate_and_clone(state, time1_cam);

    // Create the update system!
    H = Eigen::MatrixXd::Zero(9, 15);
    res = Eigen::VectorXd::Zero(9);
    R = Eigen::MatrixXd::Identity(9, 9);

    // residual (order is ori, pos, vel)
    Eigen::Matrix3d R_GtoI0 = state->_clones_IMU.at(time0_cam)->Rot();
    Eigen::Vector3d p_I0inG = state->_clones_IMU.at(time0_cam)->pos();
    Eigen::Matrix3d R_GtoI1 = state->_clones_IMU.at(time1_cam)->Rot();
    Eigen::Vector3d p_I1inG = state->_clones_IMU.at(time1_cam)->pos();
    res.block(0, 0, 3, 1) = -log_so3(R_GtoI0 * R_GtoI1.transpose());
    res.block(3, 0, 3, 1) = p_I1inG - p_I0inG;
    res.block(6, 0, 3, 1) = state->_imu->vel();
    res *= -1;

    // jacobian (order is q0, p0, q1, p1, v0)
    Hx_order.clear();
    Hx_order.push_back(state->_clones_IMU.at(time0_cam));
    Hx_order.push_back(state->_clones_IMU.at(time1_cam));
    Hx_order.push_back(state->_imu->v());
    if (state->_options.do_fej) {
      R_GtoI0 = state->_clones_IMU.at(time0_cam)->Rot_fej();
    }
    H.block(0, 0, 3, 3) = Eigen::Matrix3d::Identity();
    H.block(0, 6, 3, 3) = -R_GtoI0;
    H.block(3, 3, 3, 3) = -Eigen::Matrix3d::Identity();
    H.block(3, 9, 3, 3) = Eigen::Matrix3d::Identity();
    H.block(6, 12, 3, 3) = Eigen::Matrix3d::Identity();

    // noise (order is ori, pos, vel)
    R.block(0, 0, 3, 3) *= std::pow(1e-2, 2);
    R.block(3, 3, 3, 3) *= std::pow(1e-1, 2);
    R.block(6, 6, 3, 3) *= std::pow(1e-1, 2);

    // finally update and remove the old clone
    StateHelper::EKFUpdate(state, Hx_order, H, res, R);
    StateHelper::marginalize(state, state->_clones_IMU.at(time1_cam));
    state->_clones_IMU.erase(time1_cam);
  }

  // Finally return
  last_zupt_state_timestamp = timestamp;
  last_zupt_count++;
  return true;
}
