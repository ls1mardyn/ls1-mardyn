/**
 * @file ALLLoadBalancer.cpp
 * @author seckler, Georg von Bismarck
 * @date 4.11.2026
 */

#include "ALLLoadBalancer.h"
#include <string>
#include "ALL.hpp"
#include "utils/mardyn_assert.h"

ALLLoadBalancer::ALLLoadBalancer(MPI_Comm comm, DomainGridPoint globalSize, std::vector<double> minimalDomainSize) noexcept {
	_comm = comm;
	_minimalDomainSize = minimalDomainSize;
	
	_coversWholeDomain = {globalSize[0] == 1, globalSize[1] == 1, globalSize[2] == 1};;
}

void ALLLoadBalancer::readXML(XMLfileUnits& xmlconfig){
	ALL::LB_t mode = ALL::LB_t::UNIMPLEMENTED;
	double gamma = 4; //is the correction factor

	std::string loadBalancer("STAGGERED");
	xmlconfig.getNodeValue("mode", loadBalancer);
	
	if (loadBalancer == "STAGGERED") { //default
		mode = ALL::LB_t::STAGGERED;
	} else if (loadBalancer == "TENSOR") {
		mode = ALL::LB_t::TENSOR;
	} else if (loadBalancer == "TENSOR_MAX") {
		mode = ALL::LB_t::TENSOR_MAX;  // has not been fully tested in LS1-Mardyn and may produce unexpected performance results
	} else if (loadBalancer == "FORCEBASED" or loadBalancer == "ALL_VORONOI_ACTIVE" or loadBalancer == "HISTOGRAM") {
		std::ostringstream error_message;
		error_message << "ALLLoadBalancer: The load balancer " << loadBalancer << " is not supported by ls1-mardyn. Aborting! Please select a valid option!";
		MARDYN_EXIT(error_message.str());
	} else {
		std::ostringstream error_message;
		error_message << "ALLLoadBalancer: Unsupported load balancer " << loadBalancer << " was selected. Aborting! Please select a valid option!";
		MARDYN_EXIT(error_message.str());
	}

	//By default, ALL calculates gamma automatically in each balancing step and ignores the given value.
	const bool gammaIsSet = xmlconfig.getNodeValue("gamma", gamma);
	if (gammaIsSet) {
		if (gamma <= 0) {
			std::ostringstream error_message;
			error_message << "ALLLoadBalancer: gamma setting of " << gamma << " is illogical (must be greater than 0). Aborting! Please select a valid option!";
			MARDYN_EXIT(error_message.str());
		}
		Log::global_log->info() << "ALLLoadBalancer: using the " << loadBalancer << " load balancer with gamma of " << gamma << std::endl;
	} else {
		Log::global_log->info() << "ALLLoadBalancer: using the " << loadBalancer << " load balancer with automatically calculated gamma" << std::endl;
	}

	_all = std::make_unique<ALL::ALL<double, double>>(mode, DIMgeom, gamma);
	_all->setGammaAutoCalc(not gammaIsSet);
	_all->setCommunicator(_comm);
	_all->setMinDomainSize(_minimalDomainSize);
    _all->setup();
}

DomainBox ALLLoadBalancer::rebalance(DomainBox localBox, double work) {
	std::vector<ALL::Point<double>> domain(2, ALL::Point<double>(DIMgeom));

	domain[0][0] = localBox.min[0];
	domain[0][1] = localBox.min[1];
	domain[0][2] = localBox.min[2];

	domain[1][0] = localBox.max[0];
	domain[1][1] = localBox.max[1];
	domain[1][2] = localBox.max[2];

	_all->setVertices(domain);
	_all->setWork(work);

	std::vector<ALL::Point<double>> updatedVertices = _all->balance();
	
	return DomainBox(updatedVertices[0][0], updatedVertices[0][1], updatedVertices[0][2], updatedVertices[1][0], updatedVertices[1][1], updatedVertices[1][2]);
}
