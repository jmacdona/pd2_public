#include "lbfgsminimiser.h"
#include "pose_meta/ca_pose_meta.h"

#include <LBFGS.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>

namespace PRODART {
namespace POSE {
namespace SIM {

lbfgsminimiser::lbfgsminimiser(POTENTIALS::potentials_container_shared_ptr potentials,
                             boost::optional<bool_vector> atom_selection)
    : potentials_(std::move(potentials)),
      atom_selection_(std::move(atom_selection)),
      gradient_tolerance_(ENV::get_option_value<double>("minimiser:tol")),
      minimum_step_(ENV::get_option_value<double>("minimiser:step_size")) {}

minimiser_interface_shared_ptr new_lbfgsminimiser(POTENTIALS::potentials_container_shared_ptr potentials) {
    return minimiser_interface_shared_ptr(new lbfgsminimiser(std::move(potentials), boost::none));
}

minimiser_interface_shared_ptr new_lbfgsminimiser(POTENTIALS::potentials_container_shared_ptr potentials,
                                                 bool_vector atom_selection) {
    return minimiser_interface_shared_ptr(new lbfgsminimiser(std::move(potentials), std::move(atom_selection)));
}

bool lbfgsminimiser::make_move(META::pose_meta_shared_ptr meta_data) const {
    iterations_ = 0;
    evaluations_ = 0;
    termination_ = termination::failed;
    if (!meta_data || !meta_data->get_pose() || !potentials_) {
        std::cerr << "ERROR: LBFGS minimiser requires a pose and potentials.\n";
        return false;
    }

    const auto pose = meta_data->get_pose();
    const int atom_count = pose->get_all_atom_count();
    if (atom_selection_ && atom_selection_->size() != static_cast<std::size_t>(atom_count)) {
        std::cerr << "ERROR: minimiser: atom_selection_mask difference size to pose.\n";
        return false;
    }

    LBFGSpp::LBFGSParam<double> parameters;
    if (!std::isfinite(gradient_tolerance_) || gradient_tolerance_ < 0 ||
        !std::isfinite(minimum_step_) || minimum_step_ <= 0 || minimum_step_ > parameters.max_step ||
        steps_ > static_cast<unsigned int>(std::numeric_limits<int>::max())) {
        std::cerr << "ERROR: LBFGS minimiser has invalid tolerance, minimum step or iteration limit.\n";
        return false;
    }

    const auto print_progress = [&](const char* reason) {
        std::cout << "min_steps_completed\t";
        if (termination_ == termination::line_search_stalled) {
            std::cout << "unavailable";
        } else {
            std::cout << iterations_;
        }
        std::cout << "\tmin_steps_requested\t" << steps_
                  << "\tmin_evaluations\t" << evaluations_ << "\tmin_termination\t" << reason << '\n';
    };
    if (steps_ == 0) {
        termination_ = termination::no_work;
        print_progress("no_work");
        return true;
    }

    std::vector<int> selected;
    for (int index = 0; index < atom_count; ++index) {
        if (!atom_selection_ || (*atom_selection_)[index]) {
            selected.push_back(index);
        }
    }
    if (selected.empty()) {
        termination_ = termination::no_work;
        print_progress("no_work");
        return true;
    }

    if (selected.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / 3) ||
        meta_data->get_gradient().size() != static_cast<std::size_t>(atom_count) ||
        !pose->coords_numerically_ok()) {
        std::cerr << "ERROR: LBFGS minimiser requires indexed atoms with finite coordinates and matching gradients.\n";
        return false;
    }

    auto original_coordinates = pose->get_all_coords();
    auto original_gradient = meta_data->get_gradient();
    Eigen::VectorXd coordinates(3 * selected.size());
    Eigen::Index coordinate = 0;
    for (const int index : selected) {
        const auto point = pose->get_atom(index)->get_coords();
        for (int axis = 0; axis < 3; ++axis) {
            coordinates[coordinate++] = point[axis];
        }
    }
    auto energies = potentials_->get_default_energies_map();
    double initial_energy = 0;
    double best_energy = std::numeric_limits<double>::infinity();
    Eigen::VectorXd best_coordinates = coordinates;
    bool evaluating = false;
    const auto ca_meta_data = dynamic_cast<const META::ca_pose_meta*>(meta_data.get());
    const auto evaluate = [&](const Eigen::VectorXd& trial, Eigen::VectorXd& gradient) {
        evaluating = true;
        if (!trial.allFinite()) {
            throw std::runtime_error("nonfinite trial coordinates");
        }
        Eigen::Index component = 0;
        for (const int index : selected) {
            const auto atom = pose->get_atom(index);
            for (int axis = 0; axis < 3; ++axis) {
                atom->set_r(axis, trial[component++]);
            }
        }
        if (evaluations_ == 0 || (ca_meta_data && !ca_meta_data->can_reuse_pair_lists())) {
            meta_data->set_update_pair_lists_flag();
        }
        meta_data->recalc_pair_lists_dists();
        ++evaluations_;
        // The scorer validates the complete pose again after the metadata update.
        const double energy = potentials_->get_energy_with_gradient(meta_data, energies);
        const auto& pose_gradient = meta_data->get_gradient();
        if (!std::isfinite(energy) || pose_gradient.size() != static_cast<std::size_t>(atom_count)) {
            throw std::runtime_error("invalid energy or gradient size");
        }
        component = 0;
        for (const int index : selected) {
            for (int axis = 0; axis < 3; ++axis) {
                gradient[component++] = pose_gradient[index][axis];
            }
        }
        if (!gradient.allFinite()) {
            throw std::runtime_error("nonfinite trial gradient");
        }
        if (evaluations_ == 1) {
            initial_energy = energy;
        }
        if (energy < best_energy) {
            best_energy = energy;
            best_coordinates = trial;
        }
        evaluating = false;
        return energy;
    };
    const auto restore = [&] {
        pose->restore_coords(original_coordinates);
        meta_data->get_gradient().swap(original_gradient);
        meta_data->set_update_pair_lists_flag();
        meta_data->recalc_pair_lists_dists();
    };

    parameters.max_iterations = static_cast<int>(steps_);
    parameters.epsilon = gradient_tolerance_;
    parameters.epsilon_rel = 0;  // A translation of the pose must not relax the stopping tolerance.
    parameters.min_step = minimum_step_;

    bool stalled = false;
    unsigned int iterations = 0;
    try {
        LBFGSpp::LBFGSSolver<double, LBFGSpp::LineSearchMoreThuente> solver(parameters);
        double energy = 0;
        try {
            iterations = static_cast<unsigned int>(solver.minimize(evaluate, coordinates, energy));
        } catch (const std::runtime_error& error) {
            if (evaluating || !std::isfinite(best_energy)) {
                throw;
            }
            // More-Thuente can exhaust its search on a finite but flat or nonsmooth objective.
            // Commit the best valid point evaluated before the stall.
            coordinates = best_coordinates;
            stalled = true;
            std::cerr << "LBFGS minimiser stopped after a line-search stall (" << error.what() << ").\n";
        }

        // A line search can return an earlier trial. Commit the solver's result and refresh its metadata.
        meta_data->set_update_pair_lists_flag();
        Eigen::VectorXd final_gradient(coordinates.size());
        const double final_energy = evaluate(coordinates, final_gradient);
        const double rounding_slack = 64 * std::numeric_limits<double>::epsilon() *
                                      std::max(1.0, std::abs(initial_energy));
        if (final_energy - initial_energy > rounding_slack) {
            throw std::runtime_error("final energy exceeds the input energy after refreshing pair lists");
        }
    } catch (const std::exception& error) {
        restore();
        std::cerr << "ERROR: LBFGS minimiser: " << error.what() << '\n';
        return false;
    } catch (...) {
        restore();
        throw;
    }

    iterations_ = iterations;
    termination_ = stalled ? termination::line_search_stalled : termination::completed;
    print_progress(stalled ? "line_search_stalled" : "completed");
    return true;
}

}
}
}
