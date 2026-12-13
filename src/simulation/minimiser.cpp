/*
 * minimiser.cpp
 *
 *  Created on: 28 Sep 2010
 *      Author: jmacdona
 */

#include "minimiser.h"

#include <utility>

namespace PRODART {
namespace POSE {
namespace SIM {

minimiser_interface_shared_ptr new_minimiser(POTENTIALS::potentials_container_shared_ptr potentials_to_use) {
    return new_lbfgsminimiser(std::move(potentials_to_use));
}

minimiser_interface_shared_ptr new_minimiser(POTENTIALS::potentials_container_shared_ptr potentials_to_use,
                                            bool_vector atom_selection) {
    return new_lbfgsminimiser(std::move(potentials_to_use), std::move(atom_selection));
}

}
}
}
