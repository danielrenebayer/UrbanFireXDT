/**
 * optimization_unit_general.hpp
 *
 * This file contains all general classes / structs required
 * by the optimization implementations.
 */

#ifndef OPTIMIZATION_UNIT_GENERAL_HPP
#define OPTIMIZATION_UNIT_GENERAL_HPP

#include <algorithm>
#include <cstddef>
#include <list>
#include <string>
#include <vector>

namespace global {
    enum struct ControllerBSGridChargingMode;
    enum struct ControllerOptimizationTarget;
}

/**
 * @brief State structure for Optimization Unit.
 * 
 * This structure stores all internal state variables of the optimization unit of a control unit
 * that need to be preserved during save/restore operations.
 */
struct OptimizationUnitState {
    std::vector<double> bs_power;
    std::vector<double> bs_power_in_kW;
    std::vector<double> bs_power_out_kW;
    std::vector<double> hp_power;
    std::vector<std::vector<double>> ev_power;
    std::size_t command_offset = 0;
};


/**
 * This class represents the base class for an optimized (i.e., not rule-based) controller.
 */
class BaseOptimizedController {
    protected:
        // Coefficients shared by the solver and the persistent cache.
        struct SolverSettings {
            unsigned int horizon;
            float time_step_hours;
            float battery_self_discharge;
            float battery_efficiency_in;
            float battery_efficiency_out;
            float battery_energy_to_power_ratio;
            global::ControllerBSGridChargingMode grid_charging_mode;
            global::ControllerOptimizationTarget objective;
            float feed_in_tariff;
            double annuity_factor;
            float pv_installation_cost;
            float battery_installation_cost;
            std::vector<float> grid_demand_coefficients; ///< Effective demand tariff or emissions per time step
        };

        const unsigned long controlUnitID; ///< ID of the connected control unit
        const unsigned long n_cars; ///< Number of EVs with the given control unit as home place
        unsigned long time_horizon;
        std::vector<double> bs_power; ///< Net battery power (charge minus discharge) per time step in kW
        std::vector<double> bs_power_in_kW; ///< Battery charging power per time step in kW
        std::vector<double> bs_power_out_kW; ///< Battery discharging power per time step in kW
        std::vector<double> hp_power; ///< The heat pump power for every time step in the time horizon
        std::vector<std::vector<double>> ev_power; ///< The charging power per EV (index 0) for every time step (index 1) in the time horizon
        std::list<double> optimal_pv_size_per_section_kW; ///< If the PV size should be optimized, this value contains the optimal PV size per section in kW
        double optimal_bs_size_kWh; ///< If the BS size should be optimized, this value contains the optimal BS size in kWh

    private:
        std::size_t command_offset = 0; ///< Zero-based offset into the command schedules between optimization updates.

        void updateNetBatteryPower();

        /// Internal helper that reads the current command or returns zero when the schedule is exhausted.
        double get_current_power_kW(const std::vector<double>& schedule) const {
            return command_offset < schedule.size() ? schedule[command_offset] : 0.0;
        }

    public:
        /**
         * Constructs a new object with 0.0-initialized vectors with length of parameter time_horizon
         */
        BaseOptimizedController(unsigned long cuID, unsigned int time_horizon, unsigned long n_cars) :
            controlUnitID(cuID), n_cars(n_cars), time_horizon(time_horizon),
            bs_power(time_horizon, 0.0), bs_power_in_kW(time_horizon, 0.0),
            bs_power_out_kW(time_horizon, 0.0), hp_power(time_horizon, 0.0)
        {
            ev_power.assign(n_cars, std::vector<double>(time_horizon, 0.0));
            optimal_bs_size_kWh = 0.0;
        }

        virtual ~BaseOptimizedController() = default;

        /**
         * Returns the heat pump schedule starting at the time step of the last successful updateController() call.
         * A later controller update can overwrite the returned vector.
         */
        const std::vector<double>& get_future_hp_power_kW() { return hp_power; }

        /**
         * Returns the battery schedule starting at the time step of the last successful updateController() call.
         * A later controller update can overwrite the returned vector.
         */
        const std::vector<double>& get_future_bs_power_kW() { return bs_power; }

        /**
         * Returns each EV schedule starting at the time step of the last successful updateController() call.
         * A later controller update can overwrite the returned vectors.
         */
        const std::vector<std::vector<double>>& get_future_ev_power_kW() { return ev_power; }

        /// Returns the current battery power command in kW, or zero when the schedule is exhausted.
        double get_current_bs_power_kW() const { return get_current_power_kW(bs_power); }

        /// Returns the current heat pump power command in kW, or zero when the schedule is exhausted.
        double get_current_hp_power_kW() const { return get_current_power_kW(hp_power); }

        /**
         * Returns the current charging power command in kW, or zero when the schedule is exhausted.
         * @param ev_index Zero-based index of the EV in this control unit.
         */
        double get_current_ev_power_kW(std::size_t ev_index) const { return get_current_power_kW(ev_power[ev_index]); }

        /// Returns the current time step's offset in the schedules, capped at the schedule length.
        std::size_t get_command_offset() const { return command_offset; }

        /**
         * Returns the optimal BS size in kWh if the BS size was also part of the optimization
         */
        const std::list<double>& get_optimal_PV_size_per_section_kW() { return optimal_pv_size_per_section_kW; }

        /**
         * Returns the optimal BS size in kWh if the BS size was also part of the optimization
         */
        double get_optimal_BS_size_kWh() { return optimal_bs_size_kWh; }

        /**
         * Resets the vectors with 0.0-initialized values with length of parameter (new) parameter time_horizon
         */
        void reset(unsigned int new_horizon) {
            this->time_horizon = new_horizon;
            bs_power.assign(new_horizon, 0.0);
            bs_power_in_kW.assign(new_horizon, 0.0);
            bs_power_out_kW.assign(new_horizon, 0.0);
            hp_power.assign(new_horizon, 0.0);
            ev_power.assign(this->n_cars, std::vector<double>(new_horizon, 0.0));
            command_offset = 0;
        }


        /** 
         * Saves the internal state of the optimization unit.
         * @return: Returns an OptimizationUnitState struct containing all relevant internal state variables.
         */
        OptimizationUnitState saveInternalState() const {
            OptimizationUnitState state;
            state.bs_power = bs_power;
            state.bs_power_in_kW = bs_power_in_kW;
            state.bs_power_out_kW = bs_power_out_kW;
            state.hp_power = hp_power;
            state.ev_power = ev_power;
            state.command_offset = command_offset;
            return state;
        }

        /**
         * Restores the internal state of the optimization unit from a previously saved state.
         * @param state: The OptimizationUnitState struct containing all relevant internal state variables.
         */
        void restoreInternalState(const OptimizationUnitState& state) {
            bs_power = state.bs_power;
            bs_power_in_kW = state.bs_power_in_kW;
            bs_power_out_kW = state.bs_power_out_kW;
            hp_power = state.hp_power;
            ev_power = state.ev_power;
            command_offset = state.command_offset;
        }


        /**
         * Increments the command offset by one, up to the schedule length.
         * At that limit, all current-command getters return zero.
         */
        void advanceCommandSchedule() {
            if (command_offset < bs_power.size())
                ++command_offset;
        }

        /**
         * @brief Solves the optimization for the current horizon and stores its commands and sizing results.
         * Uses the persistent cache when --read-and-write-optimization-cache is enabled.
         * On success, the command schedule starts at ts and its first command is immediately current.
         * 
         * If parameter optimize_PV_size is set to true, the value of the parameter future_pv_generation_kW is ignored, and parameters total_PV_generation_per_section_kW and must be a valid reference.
         * Otherwise, the last two parameters are ignored.
         * If parameter optimize_BS_size is set to true, the value of max_e_bs_kWh and max_p_cs_kW are ignored. They are a result of the optimization. Moreover, in this case, current_bs_charge_kWh must be set to 0.0.
         *
         * @param ts: The current time step ID
         * @param max_p_bs_kW: Maximum battery power in kW
         * @param max_e_bs_kWh: Battery capacity in kWh
         * @param max_p_cs_kW: Maximum charging station power in kW
         * @param current_bs_charge_kWh: Current charge of the battery in kWh
         * @param future_resid_demand_kW: Vector with future residential energy demand in kW per time step in the horizon
         * @param future_pv_generation_kW: Vector with future PV generation power in kW per time step in the horizon
         * @param future_hp_shiftable_maxP: Vector with maximum power of the heat pump per time step
         * @param future_hp_shiftable_minP: Vector with minimum power of the heat pump per time step
         * @param future_hp_shiftable_maxE: Vector with maximum accumulated energy consumption of the heat pump in kWh until the end of each time step in the horizon
         * @param future_hp_shiftable_minE: Vector with minimum accumulated energy consumption of the heat pump in kWh until the end of each time step in the horizon
         * @param future_ev_shiftable_maxE: Vector with maximum accumulated energy consumption of the charging station in kWh for every step over the considered horizon (first index) and every EV (second index)
         * @param future_ev_shiftable_minE: Vector with minimum accumulated energy consumption of the charging station in kWh for every step over the considered horizon (first index) and every EV (second index)
         * @param future_ev_maxP: Vector with maximum charging power per EV in kW for every step over the considered horizon (first index) and every EV (second index)
         * @param optimize_PV_size: Flag indicating if the PV size (per section) should be part of the optimization
         * @param optimize_BS_size: Flag indicating if the BS size should be part of the optimization
         * @param total_PV_generation_per_section_kW: Total PV generation over the simulation horizon. Only required, if PV sizing (flag optimize_PV_size) is also a result of the optimization - otherwise, this parameter can be NULL
         * @param max_PV_power_per_section_kWp: The maximum installable power per roof section in kWp. Only required, if PV sizing (flag optimize_PV_size) is also a result of the optimization - otherwise, this parameter can be NULL
         *
         * @return: Returns a boolean value, with true indicating if the optimization succeded, or false indicating an error (e.g., an unfeasable problem)
         */
        bool updateController(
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
        );

        static unsigned long getCacheReadCount(); ///< Total number of read cache files
        static unsigned long getOptimizationCallCount(); ///< Total solver calls, excluding cache hits
        static unsigned long getCurrentOptimizationVariableCount(); ///< Estimated variables in active solves when the parallel variable limit is enabled

    protected:
        virtual const std::string& solverCacheVersion() const = 0;
        virtual bool solve(
            const SolverSettings& settings,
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
        ) = 0;
};

#endif

