#pragma once

#include <array>
#include <cmath>
#include <cstddef>

// Pressure admission for a timestamp-ordered, recorded sensor replay.
class PressureReplayGate {
public:
    explicit PressureReplayGate(double window_s = 1.2)
        : window_s_(window_s),
          valid_window_(std::isfinite(window_s) && window_s > 0.0) {}

    // Call when replay reaches a recorded release marker, before pressure at the
    // same timestamp. This method only closes the pressure gate for this replay.
    void observeRecordedRelease() {
        recorded_release_seen_ = true;
    }

    bool recordedReleaseSeen() const {
        return recorded_release_seen_;
    }

    bool accept(double time_s, double pressure_pa) {
        if (!valid_window_ || recorded_release_seen_ || !std::isfinite(time_s) ||
            time_s < 0.0 || !std::isfinite(pressure_pa) || pressure_pa <= 0.0) {
            return false;
        }

        if (size_ > 0 && time_s <= sampleAt(size_ - 1).time_s) {
            return false;
        }
        while (size_ > 0 && time_s - sampleAt(0).time_s > window_s_ + TIME_TOLERANCE_S) {
            discardOldest();
        }
        if (size_ == samples_.size()) {
            discardOldest();
        }

        // Keep rejected readings in history so scatter is measured on actual input.
        samples_[(first_ + size_) % samples_.size()] = Sample{time_s, pressure_pa};
        ++size_;

        const double span_s = time_s - sampleAt(0).time_s;
        if (size_ < MIN_SAMPLES || span_s + TIME_TOLERANCE_S < MIN_WINDOW_FRACTION * window_s_) {
            return false;
        }

        // Use offsets from the newest sample to keep the sums small.
        double time_sum = 0.0;
        double pressure_sum = 0.0;
        double time_squared_sum = 0.0;
        double pressure_squared_sum = 0.0;
        double time_pressure_sum = 0.0;
        for (std::size_t i = 0; i < size_; ++i) {
            const Sample& sample = sampleAt(i);
            const double t = sample.time_s - time_s;
            const double p = sample.pressure_pa - pressure_pa;
            time_sum += t;
            pressure_sum += p;
            time_squared_sum += t * t;
            pressure_squared_sum += p * p;
            time_pressure_sum += t * p;
        }

        const double inverse_count = 1.0 / static_cast<double>(size_);
        const double time_squared = time_squared_sum - time_sum * time_sum * inverse_count;
        const double time_pressure = time_pressure_sum - time_sum * pressure_sum * inverse_count;
        if (time_squared <= 0.0 || time_pressure <= 0.0) {
            return false;
        }

        const double slope = time_pressure / time_squared;
        const double pressure_squared =
            pressure_squared_sum - pressure_sum * pressure_sum * inverse_count;
        const double residual_sum = pressure_squared - slope * time_pressure;
        // Round-off can make the residual sum slightly negative for a linear trace.
        const double residual_variance =
            (residual_sum < 0.0 ? 0.0 : residual_sum) * inverse_count;
        const double fitted_rise = slope * span_s;
        return fitted_rise * fitted_rise >= MIN_RISE_TO_RMS_SQUARED * residual_variance;
    }

private:
    static constexpr std::size_t MIN_SAMPLES = 5;
    static constexpr double MIN_WINDOW_FRACTION = 0.8;
    static constexpr double MIN_RISE_TO_RMS_SQUARED = 9.0;
    static constexpr double TIME_TOLERANCE_S = 1e-9;

    struct Sample {
        double time_s;
        double pressure_pa;
    };

    const Sample& sampleAt(std::size_t index) const {
        return samples_[(first_ + index) % samples_.size()];
    }

    void discardOldest() {
        first_ = (first_ + 1) % samples_.size();
        --size_;
    }

    double window_s_;
    bool valid_window_;
    bool recorded_release_seen_ = false;
    std::array<Sample, 32> samples_{};
    std::size_t first_ = 0;
    std::size_t size_ = 0;
};
