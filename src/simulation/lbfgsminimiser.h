#ifndef PD2_LBFGSMINIMISER_H
#define PD2_LBFGSMINIMISER_H

#include <cstddef>
#include <vector>

#include <boost/optional.hpp>

#include "minimiser_interface.h"
#include "potentials/potentials_container.h"

namespace PRODART {
namespace POSE {
namespace SIM {

using bool_vector = std::vector<bool>;

minimiser_interface_shared_ptr new_lbfgsminimiser(POTENTIALS::potentials_container_shared_ptr potentials);
minimiser_interface_shared_ptr new_lbfgsminimiser(POTENTIALS::potentials_container_shared_ptr potentials,
                                                 bool_vector atom_selection);

class lbfgsminimiser final : public minimiser_interface {
    friend minimiser_interface_shared_ptr new_lbfgsminimiser(POTENTIALS::potentials_container_shared_ptr potentials);
    friend minimiser_interface_shared_ptr new_lbfgsminimiser(POTENTIALS::potentials_container_shared_ptr potentials,
                                                            bool_vector atom_selection);

public:
    enum class termination { failed, no_work, completed, line_search_stalled };

    bool make_move(META::pose_meta_shared_ptr meta_data) const override;
    void set_steps(unsigned int steps) override { steps_ = steps; }
    void set_tol(double tolerance) override { gradient_tolerance_ = tolerance; }

    // The LBFGS++ line search uses its own strong Wolfe constants.
    void set_lin_min_tol(double) override {}

    // The solver returns its iteration count only on normal completion.
    unsigned int get_iterations() const { return iterations_; }
    std::size_t get_evaluations() const { return evaluations_; }
    termination get_termination() const { return termination_; }

private:
    lbfgsminimiser(POTENTIALS::potentials_container_shared_ptr potentials,
                   boost::optional<bool_vector> atom_selection);

    POTENTIALS::potentials_container_shared_ptr potentials_;
    boost::optional<bool_vector> atom_selection_;
    unsigned int steps_ = 500;
    double gradient_tolerance_;
    double minimum_step_;
    mutable unsigned int iterations_ = 0;
    mutable std::size_t evaluations_ = 0;
    mutable termination termination_ = termination::failed;
};

}
}
}

#endif  // PD2_LBFGSMINIMISER_H
