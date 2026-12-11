#include "optimization_unit_general.hpp"

#include <array>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <mutex>
#include <string_view>
#include <type_traits>
#include <utility>
#include <unistd.h>

#include <boost/uuid/name_generator_sha1.hpp>
#include <boost/uuid/uuid_io.hpp>
#include <zlib.h>

#include "global.h"

namespace {
namespace fs = std::filesystem;

// Bump this when the binary layout or the optimization formulation changes.
constexpr std::string_view cache_version = "UrbanFireXDT optimization cache v2";

class BinaryInputs {
    std::string bytes;

public:
    const std::string& data() const { return bytes; }

    void append(std::string_view value) {
        append(std::uint64_t(value.size()));
        bytes.append(value);
    }

    template<typename T>
        requires std::is_arithmetic_v<T>
    void append(const T& value) {
        bytes.append(reinterpret_cast<const char*>(&value), sizeof(T));
    }

    template<typename T>
    void append(const std::vector<T>& values) {
        append(std::uint64_t(values.size()));
        if constexpr (std::is_arithmetic_v<T>) {
            if (!values.empty())
                bytes.append(reinterpret_cast<const char*>(values.data()), values.size() * sizeof(T));
        } else {
            for (const auto& value : values)
                append(value);
        }
    }

    template<typename T>
    void append(const std::list<T>& values) {
        append(std::uint64_t(values.size()));
        for (const auto& value : values)
            append(value);
    }

    template<typename T>
    void append(const T* values) {
        append(std::uint8_t(values != nullptr));
        if (values != nullptr)
            append(*values);
    }
};

using GzipFile = std::unique_ptr<gzFile_s, decltype(&gzclose)>;

bool readBytes(gzFile file, void* destination, std::size_t size) {
    auto* bytes = static_cast<char*>(destination);
    while (size != 0) {
        const auto chunk = static_cast<unsigned int>(std::min<std::size_t>(size, 1 << 20));
        if (gzread(file, bytes, chunk) != static_cast<int>(chunk))
            return false;
        bytes += chunk;
        size -= chunk;
    }
    return true;
}

bool writeBytes(gzFile file, const void* source, std::size_t size) {
    const auto* bytes = static_cast<const char*>(source);
    while (size != 0) {
        const auto chunk = static_cast<unsigned int>(std::min<std::size_t>(size, 1 << 20));
        if (gzwrite(file, bytes, chunk) != static_cast<int>(chunk))
            return false;
        bytes += chunk;
        size -= chunk;
    }
    return true;
}

bool matchesInputs(gzFile file, std::string_view inputs) {
    std::array<char, 32768> buffer;
    while (!inputs.empty()) {
        const auto chunk = std::min(buffer.size(), inputs.size());
        if (!readBytes(file, buffer.data(), chunk) || std::string_view(buffer.data(), chunk) != inputs.substr(0, chunk))
            return false;
        inputs.remove_prefix(chunk);
    }
    return true;
}

struct CachedResult {
    OptimizationUnitState commands;
    std::list<double> pv_sizes;
    double battery_size = 0.0;
};

bool loadCachedResult(const fs::path& path, std::string_view inputs, unsigned long horizon,
                      unsigned long n_cars, std::size_t n_pv_sections, bool optimize_battery,
                      CachedResult& result) {
    GzipFile file(gzopen(path.c_str(), "rb"), gzclose);
    if (!file || gzdirect(file.get()) || !matchesInputs(file.get(), inputs))
        return false;

    // Derive all output dimensions from the current request, never from the file.
    auto readCommands = [&](std::vector<double>& commands) {
        commands.resize(horizon);
        return readBytes(file.get(), commands.data(), commands.size() * sizeof(double));
    };
    if (!readCommands(result.commands.bs_power_in_kW) ||
        !readCommands(result.commands.bs_power_out_kW) ||
        !readCommands(result.commands.hp_power))
        return false;
    result.commands.ev_power.resize(n_cars);
    for (auto& commands : result.commands.ev_power) {
        if (!readCommands(commands))
            return false;
    }
    result.pv_sizes.resize(n_pv_sections);
    for (auto& size : result.pv_sizes) {
        if (!readBytes(file.get(), &size, sizeof(size)))
            return false;
    }
    if (optimize_battery && !readBytes(file.get(), &result.battery_size, sizeof(result.battery_size)))
        return false;

    // Read through the gzip trailer, so truncated data or a bad checksum is a cache miss.
    char extra;
    return gzread(file.get(), &extra, 1) == 0 && gzclose(file.release()) == Z_OK;
}

void saveCachedResult(const fs::path& path, std::string_view inputs,
                      const std::vector<double>& bs_power_in_kW, const std::vector<double>& bs_power_out_kW,
                      const std::vector<double>& hp_power,
                      const std::vector<std::vector<double>>& ev_power, const std::list<double>* pv_sizes,
                      const double* battery_size) {
    std::error_code error;
    fs::create_directories(path.parent_path(), error);
    if (error)
        return;

    std::string temporary_path = path.string() + ".XXXXXX";
    const int fd = mkstemp(temporary_path.data());
    if (fd == -1)
        return;

    GzipFile file(gzdopen(fd, "wb3"), gzclose);
    if (!file) {
        close(fd);
        fs::remove(temporary_path, error);
        return;
    }

    auto writeCommands = [&](const std::vector<double>& commands) {
        return writeBytes(file.get(), commands.data(), commands.size() * sizeof(double));
    };
    bool written = writeBytes(file.get(), inputs.data(), inputs.size()) &&
        writeCommands(bs_power_in_kW) && writeCommands(bs_power_out_kW) && writeCommands(hp_power);
    for (const auto& commands : ev_power)
        written = written && writeCommands(commands);
    if (pv_sizes != nullptr) {
        for (const auto& size : *pv_sizes)
            written = written && writeBytes(file.get(), &size, sizeof(size));
    }
    if (battery_size != nullptr)
        written = written && writeBytes(file.get(), battery_size, sizeof(*battery_size));

    // Publish only a complete entry. Concurrent writers use distinct temporary files.
    const int close_status = gzclose(file.release());
    if (written && close_status == Z_OK) {
        fs::rename(temporary_path, path, error);
        if (!error)
            return;
    }
    fs::remove(temporary_path, error);
}

std::atomic<unsigned long> read_cache_files{0};
std::atomic<unsigned long> optimization_calls{0};
std::atomic<unsigned long> current_optimization_vars{0};
std::mutex optimization_vars_mutex;
std::condition_variable optimization_vars_available;

class OptimizationSlot {
    const unsigned long n_vars;

public:
    OptimizationSlot(unsigned long n_vars, unsigned long limit) : n_vars(limit > 0 ? n_vars : 0) {
        if (this->n_vars == 0)
            return;
        std::unique_lock lock(optimization_vars_mutex);
        optimization_vars_available.wait(lock, [&] {
            const auto running = current_optimization_vars.load();
            // Always allow one optimization, even if it exceeds the limit by itself.
            return running == 0 || (running < limit && this->n_vars <= limit - running);
        });
        current_optimization_vars += this->n_vars;
    }

    ~OptimizationSlot() {
        if (n_vars == 0)
            return;
        {
            std::lock_guard lock(optimization_vars_mutex);
            current_optimization_vars -= n_vars;
        }
        optimization_vars_available.notify_all();
    }
};
}

unsigned long BaseOptimizedController::getCacheReadCount() {
    return read_cache_files;
}

unsigned long BaseOptimizedController::getOptimizationCallCount() {
    return optimization_calls;
}

unsigned long BaseOptimizedController::getCurrentOptimizationVariableCount() {
    return current_optimization_vars;
}

void BaseOptimizedController::updateNetBatteryPower() {
    bs_power.resize(bs_power_in_kW.size());
    std::transform(bs_power_in_kW.begin(), bs_power_in_kW.end(), bs_power_out_kW.begin(),
                   bs_power.begin(), [](double charge, double discharge) { return charge - discharge; });
}

bool BaseOptimizedController::updateController(
    const unsigned long ts,
    double max_p_bs_kW,
    double max_e_bs_kWh,
    double max_p_cs_kW,
    double current_bs_charge_kWh,
    const std::vector<float>& future_resid_demand_kW,
    const std::vector<double>& future_pv_generation_kW,
    const std::vector<double>& future_hp_shiftable_maxP,
    const std::vector<double>& future_hp_shiftable_minP,
    const std::vector<double>& future_hp_shiftable_maxE,
    const std::vector<double>& future_hp_shiftable_minE,
    const std::vector<const std::vector<double>*>* future_ev_shiftable_maxE,
    const std::vector<const std::vector<double>*>* future_ev_shiftable_minE,
    const std::vector<const std::vector<double>*>* future_ev_maxP,
    const bool optimize_PV_size,
    const bool optimize_BS_size,
    const std::list<std::vector<double>>* total_PV_generation_per_section_kW,
    const std::list<double>* max_PV_power_per_section_kWp
) {
    const auto objective = Global::get_controller_optimization_target();
    const bool electricity_costs = objective == global::ControllerOptimizationTarget::ElectricityCosts;
    const bool peak_load = objective == global::ControllerOptimizationTarget::PeakLoad;
    SolverSettings settings{
        .horizon = Global::get_control_horizon_in_ts(),
        .time_step_hours = Global::get_time_step_size_in_h(),
        .battery_self_discharge = Global::get_exp_bess_self_ds_ts(),
        .battery_efficiency_in = Global::get_exp_bess_effi_in(),
        .battery_efficiency_out = Global::get_exp_bess_effi_out(),
        .battery_energy_to_power_ratio = optimize_BS_size ? Global::get_exp_bess_E_P_ratio() : 0.0f,
        .grid_charging_mode = Global::get_controller_bs_grid_charging_mode(),
        .objective = objective,
        .feed_in_tariff = electricity_costs ? Global::get_feed_in_tariff() : 0.0f,
        .annuity_factor = electricity_costs && (optimize_PV_size || optimize_BS_size) ? Global::get_annuity_factor() : 0.0,
        .pv_installation_cost = electricity_costs && optimize_PV_size ? Global::get_inst_cost_PV_per_kWp() : 0.0f,
        .battery_installation_cost = electricity_costs && optimize_BS_size ? Global::get_inst_cost_BS_per_kWh() : 0.0f,
        .grid_demand_coefficients = {}
    };
    if (!peak_load) {
        const float* series = electricity_costs ? global::eprices_local_ts : global::emission_ts;
        const float fallback = electricity_costs ? Global::get_demand_tariff() : Global::get_emissions_g_CO2eq_per_kWh();
        settings.grid_demand_coefficients.assign(settings.horizon, fallback);
        // Keep the solvers' existing fallback at and beyond the last simulation step.
        const auto n_timesteps = Global::get_n_timesteps();
        if (series != nullptr && ts > 0 && ts < n_timesteps) {
            const auto count = std::min<unsigned long>(settings.horizon, n_timesteps - ts);
            std::copy_n(series + (ts - 1), count, settings.grid_demand_coefficients.begin());
        }
    }

    const bool cache_enabled = Global::get_read_and_write_optimization_cache();
    BinaryInputs inputs;
    fs::path cache_path;
    if (cache_enabled) {
        inputs.append(cache_version);
        inputs.append(solverCacheVersion());
        inputs.append(std::uint64_t(controlUnitID));
        inputs.append(std::uint64_t(ts));
        inputs.append(std::uint64_t(settings.horizon));
        inputs.append(std::uint64_t(n_cars));
        inputs.append(max_p_bs_kW);
        inputs.append(max_e_bs_kWh);
        inputs.append(max_p_cs_kW);
        inputs.append(current_bs_charge_kWh);
        inputs.append(future_resid_demand_kW);
        inputs.append(future_pv_generation_kW);
        inputs.append(future_hp_shiftable_maxP);
        inputs.append(future_hp_shiftable_minP);
        inputs.append(future_hp_shiftable_maxE);
        inputs.append(future_hp_shiftable_minE);
        inputs.append(future_ev_shiftable_maxE);
        inputs.append(future_ev_shiftable_minE);
        inputs.append(future_ev_maxP);
        inputs.append(std::uint8_t(optimize_PV_size));
        inputs.append(std::uint8_t(optimize_BS_size));
        inputs.append(total_PV_generation_per_section_kW);
        inputs.append(max_PV_power_per_section_kWp);
        inputs.append(settings.time_step_hours);
        inputs.append(settings.battery_self_discharge);
        inputs.append(settings.battery_efficiency_in);
        inputs.append(settings.battery_efficiency_out);
        inputs.append(settings.battery_energy_to_power_ratio);
        inputs.append(std::int32_t(settings.grid_charging_mode));
        inputs.append(std::int32_t(settings.objective));
        inputs.append(settings.feed_in_tariff);
        inputs.append(settings.annuity_factor);
        inputs.append(settings.pv_installation_cost);
        inputs.append(settings.battery_installation_cost);
        inputs.append(settings.grid_demand_coefficients);

        const boost::uuids::name_generator_sha1 hash(boost::uuids::ns::url());
        const auto key = boost::uuids::to_string(hash(inputs.data().data(), inputs.data().size()));
        cache_path = fs::path(Global::get_optimization_cache_dir_path()) / "optimization-results" /
            std::to_string(controlUnitID) / (std::to_string(ts) + "-" + key + ".bin.gz");

        const auto n_pv_sections = optimize_PV_size ? total_PV_generation_per_section_kW->size() : 0;
        CachedResult cached;
        if (settings.horizon == time_horizon &&
            loadCachedResult(cache_path, inputs.data(), time_horizon, n_cars, n_pv_sections, optimize_BS_size, cached)) {
            bs_power_in_kW = std::move(cached.commands.bs_power_in_kW);
            bs_power_out_kW = std::move(cached.commands.bs_power_out_kW);
            updateNetBatteryPower();
            hp_power = std::move(cached.commands.hp_power);
            ev_power = std::move(cached.commands.ev_power);
            if (optimize_PV_size)
                optimal_pv_size_per_section_kW = std::move(cached.pv_sizes);
            if (optimize_BS_size)
                optimal_bs_size_kWh = cached.battery_size;
            command_offset = 0;
            read_cache_files++;
            return true;
        }
    }

    const unsigned long horizon = settings.horizon;
    unsigned long n_vars = horizon * (10 + 2 * n_cars) + 1;
    if (settings.grid_charging_mode == global::ControllerBSGridChargingMode::NoGridCharging)
        n_vars += horizon * 4;
    else if (settings.grid_charging_mode == global::ControllerBSGridChargingMode::OnlyGridCharging)
        n_vars += horizon * 6;
    if (peak_load)
        ++n_vars;

    {
        const OptimizationSlot slot(n_vars, Global::get_max_parallel_opti_vars());
        ++optimization_calls;
        if (!solve(settings, ts, max_p_bs_kW, max_e_bs_kWh, max_p_cs_kW, current_bs_charge_kWh,
                   future_resid_demand_kW, future_pv_generation_kW,
                   future_hp_shiftable_maxP, future_hp_shiftable_minP,
                   future_hp_shiftable_maxE, future_hp_shiftable_minE,
                   future_ev_shiftable_maxE, future_ev_shiftable_minE, future_ev_maxP,
                   optimize_PV_size, optimize_BS_size,
                   total_PV_generation_per_section_kW, max_PV_power_per_section_kWp))
            return false;
    }

    updateNetBatteryPower();
    command_offset = 0;
    if (cache_enabled && settings.horizon == time_horizon) {
        saveCachedResult(cache_path, inputs.data(), bs_power_in_kW, bs_power_out_kW, hp_power, ev_power,
                         optimize_PV_size ? &optimal_pv_size_per_section_kW : nullptr,
                         optimize_BS_size ? &optimal_bs_size_kWh : nullptr);
    }
    return true;
}
