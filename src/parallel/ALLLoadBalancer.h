/**
 * @file ALLLoadBalancer.h
 * @author seckler, Georg von Bismarck
 * @date 4.11.2026
 */

#pragma once
#ifdef ENABLE_ALLLBL
#include <ALL.hpp>
#include "LoadBalancer.h"

/** 
 * Integration of A Loadbalancing Library (ALL) into LS1 for use through GeneralDomainDecomposition
 */ 
class ALLLoadBalancer : public LoadBalancer {
public:

	/**
     * Constructs from two corner points.
     * @param comm !Cartesian-Communicator! 
	 * @param globalSize global Domain Size
	 * @param minimalDomainSize
     */
	ALLLoadBalancer(MPI_Comm comm, DomainGridPoint globalSize, std::vector<double> minimalDomainSize) noexcept;
	~ALLLoadBalancer() override = default;

	/** 
	 * documentation see base class (LoadBalancer.h)
	 */ 
	DomainBox rebalance(DomainBox localBox, double work) override;

	/** @brief Read in XML configuration for ALLLoadBalancer and set up the ALL library.
	 *
	 * The following xml object structure is handled by this method:
	 * \code{.xml}
	   <loadBalancer type="ALL">
	     <!-- Balancing method of the ALL library.
	          TENSOR_MAX is also accepted, but is BETA and not fully tested in ls1-mardyn.
	          The ALL methods FORCEBASED, VORONOI and HISTOGRAM are not supported.
	          Default: STAGGERED -->
	     <mode>STAGGERED OR TENSOR</mode>
	     <!-- Correction factor (damping) of the border shift, larger values lead to smaller shifts. If not set, gamma is
	          calculated automatically in each balancing step. If set, the automatic calculation is disabled and the given value is used. 
	 		   Must be > 0.
	          Default: not set (automatic) -->
	     <gamma>DOUBLE</gamma>
	   </loadBalancer>
	  \endcode
	 * @throws MARDYN_EXIT if invalid settings
	 */
	void readXML(XMLfileUnits& xmlconfig) override;

	/** 
	 * documentation see base class (LoadBalancer.h)
	 */ 
	std::array<bool, DIMgeom> getCoversWholeDomain() noexcept override { return _coversWholeDomain; }

private:
	std::unique_ptr<ALL::ALL<double, double>> _all;
	MPI_Comm _comm;

	std::vector<double> _minimalDomainSize{};
	std::array<bool, DIMgeom> _coversWholeDomain{};
};
#endif
