/*
 * minimiser.h
 *
 *  Created on: 28 Sep 2010
 *      Author: jmacdona
 */

#ifndef MINIMISER_H_
#define MINIMISER_H_

#include "lbfgsminimiser.h"


namespace PRODART {
namespace POSE {
namespace SIM {

minimiser_interface_shared_ptr new_minimiser(POTENTIALS::potentials_container_shared_ptr potentials_to_use);
minimiser_interface_shared_ptr new_minimiser(POTENTIALS::potentials_container_shared_ptr potentials_to_use,
                                            bool_vector atom_selection);

}
}
}

#endif /* MINIMISER_H_ */
