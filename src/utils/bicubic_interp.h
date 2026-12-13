//
//  bicubic_interp.h
//  bicubic_interp
//
//  Created by jmacdon on 10/01/2016.
//  Copyright (c) 2016 James MacDonald. All rights reserved.
//

#ifndef bicubic_interp_bicubic_interp_h
#define bicubic_interp_bicubic_interp_h

#include "boost/array.hpp"
#include "boost/multi_array.hpp"
#include "bicubic_kernel.h"


class bicubic_interp {
	
public:
	typedef boost::multi_array<double, 2> mat_type;
	typedef boost::array<double, 4> array4_type;
	typedef boost::array<double, 16> array16_type;
	
	
	
public:
	mat_type c;
	double   x_lower,   x_upper,   y_lower,   y_upper;
	double x_size, y_size;
	
public:
	
	bicubic_interp(): c(boost::extents[4][4]),
	x_lower(0), x_upper(0), y_lower(0), y_upper(0),
	x_size(0), y_size(0){
		//c.assign(0);
	}
	
	// array4_type arrays are in the order 1:f(x_lower, y_lower), 2:f(x_upper, y_lower), 3:f(x_upper, y_upper), 4:f(x_lower, y_upper)
	bicubic_interp(array4_type f, array4_type df_dx, array4_type df_dy, array4_type d2f_dxdy,
				   double   x_lower_, double x_upper_, double y_lower_, double y_upper_) : c(boost::extents[4][4]),
	x_lower(x_lower_), x_upper(x_upper_), y_lower(y_lower_), y_upper(y_upper_),
	x_size(x_upper - x_lower), y_size(y_upper - y_lower){
		
		histogram_interpolation::set_bicubic_coefficients(f, df_dx, df_dy, d2f_dxdy, x_size, y_size, c);
	}
	
	double get_interp_val(const double x, const double y, double &df_dx, double &df_dy) const{
		const double t = (x - x_lower) / x_size;
		const double u = (y - y_lower) / y_size;
		return histogram_interpolation::evaluate_bicubic(c, t, u, x_size, y_size, df_dx, df_dy);
	}
	
	
};

#endif
