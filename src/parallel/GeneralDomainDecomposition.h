/**
 * @file GeneralDomainDecomposition.h
 * @author seckler, Georg von Bismarck
 * @date 27.10.2026
 */

#pragma once

#include <optional>
#include "Domain.h"
#include "particleContainer/ParticleContainer.h"
#include "DomainDecompMPIBase.h"
#include "LoadBalancer.h"



/**
 * This decomposition is meant to be able to call arbitrary load balancers.
 */
class GeneralDomainDecomposition : public DomainDecompMPIBase {
public:
    /**
	 * Constructor of GeneralDomainDecomposition.
	 * @param cutoffRadius
	 * @param skin
	 * @param domain
	 */
	GeneralDomainDecomposition(double cutoffRadius, double skin, Domain* domain);

	/**
	 * Constructor of GeneralDomainDecomposition.
	 * @param cutoffRadius
	 * @param skin
	 * @param domain
	 * @param comm Main MPI Communicator
	 */
	GeneralDomainDecomposition(double cutoffRadius, double skin, Domain* domain, MPI_Comm comm);

	// documentation see base class (DomainDecompBase.h)
	~GeneralDomainDecomposition() override;

	/** @brief Read in XML configuration for GeneralDomainDecomposition and all its included objects.
	 *
	 * The following xml object structure is handled by this method.
	 * All settings are optional unless marked as required. Optional settings that are not set use their default.
	 * \code{.xml}
	   <parallelisation type="GeneralDomainDecomposition">
	     <!-- timerForLoad, timerForLoad_AveragingLength and boundaries are handled by Simulation -->

	     <!-- Settings handled by DomainDecompMPIBase. CommunicationScheme is ignored, direct-pp is always used.
	          With AutoPas, the full shell (fs) zonal method is used. -->
	     <!-- Use non-blocking (overlapping) collective communication for the global values. Requires MPI 3.
	          Default: no -->
	     <overlappingCollectives>yes OR no</overlappingCollectives>
	     <!-- Time step from which the overlapping collectives are used. Only read if overlappingCollectives is enabled.
	          Default: 5 -->
	     <overlappingStartAtStep>UINT</overlappingStartAtStep>
	     <!-- Exchange particles with the own process (e.g. periodic boundary with only one process in a dimension)
	          locally instead of via MPI.
	          Default: yes -->
	     <useSequentialFallback>yes OR no</useSequentialFallback>

	     <!-- Number of time steps between two rebalancing attempts after the initial phase.
	          Default: 10000 -->
	     <updateFrequency>UINT</updateFrequency>
	     <!-- Number of time steps of the initial phase, in which initialPhaseFrequency is used instead of updateFrequency.
	          Default: 0 (no initial phase) -->
	     <initialPhaseTime>UINT</initialPhaseTime>
	     <!-- Number of time steps between two rebalancing attempts during the initial phase.
	          Default: 500 -->
	     <initialPhaseFrequency>UINT</initialPhaseFrequency>

	     <!-- Imbalance thresholds, at most one of them may be set. A rebalancing attempt is only carried out if the
	          imbalance of the load (lastTraversalTime) of all processes is larger than the threshold. Otherwise the
	          rebalancing is skipped and a normal particle exchange is performed.
	          Default: 0 (disabled, every rebalancing attempt is carried out) -->
	     <!-- Threshold for the coefficient of variation (standard deviation / mean) of the load. Must be > 0. -->
	     <imbalanceThresholdCV>DOUBLE</imbalanceThresholdCV>
	     <!-- Threshold for the maximum divided by the minimum of the load. Must be >= 1. -->
	     <imbalanceThresholdMinMax>DOUBLE</imbalanceThresholdMinMax>

	     <!-- Maximum allowed geometric similarity (intersection over union) between the previous change and the proposed
	          change of the domain decomposition. A value of 1 means that the proposed change undoes the previous change.
	          Proposed changes with a higher similarity are discarded, and a normal particle exchange is performed.
	          Range: (0, 1]. Default: 1 (disabled) -->
	     <maximumRepeatedLoadChange>DOUBLE</maximumRepeatedLoadChange>

	     <!-- Number of processes in each dimension. The product must be equal to the number of processes.
	          A value of 0 lets MPI choose this dimension, a missing value counts as 0.
	          Default: (chosen by MPI_Dims_create) -->
	     <MPIGridDims><x>INT</x><y>INT</y><z>INT</z></MPIGridDims>

	     <!-- By default, the minimal domain size is the skin of the datastructure plus cutoff (AutoPas) or plus
	          2 * cutoff (otherwise). skinDims replaces the skin of the datastructure in this sum, separately for each
	          dimension. The datastructure itself is not affected. All three values must be set and must not be smaller
	          than the skin of the datastructure.
	          Default: skin of the datastructure in each dimension -->
	     <skinDims><x>DOUBLE</x><y>DOUBLE</y><z>DOUBLE</z></skinDims>

	     <!-- Grid to which the boundaries of the subdomains are latched. Either one value for all dimensions or three
	          comma separated values for x, y and z. Also sets the minimal domain size to the grid size. Unless
	          minimalDomainSize is set, each value must therefore be at least the skin of the datastructure plus cutoff
	          (AutoPas) or plus 2 * cutoff (otherwise), and must not be larger than the initial subdomain.
	          Default: not set (no latching) -->
	     <gridSize>DOUBLE OR DOUBLE,DOUBLE,DOUBLE</gridSize>

	     <!-- Minimal size of a subdomain in each dimension. Overwrites the minimal domain size derived from skinDims or
	          gridSize. All three values must be set. Each value must be at least the skin of the datastructure plus
	          cutoff (AutoPas) or plus 2 * cutoff (otherwise), and must not be larger than the initial subdomain.
	          Default: derived from skinDims or gridSize -->
	     <minimalDomainSize><x>DOUBLE</x><y>DOUBLE</y><z>DOUBLE</z></minimalDomainSize>

	     <!-- Required. Load balancer used for the rebalancing. Currently only type="ALL" is supported. -->
	     <loadBalancer type="ALL">
	       <!-- Settings of the ALL load balancer, documented in ALLLoadBalancer::readXML() -->
	     </loadBalancer>
	   </parallelisation>
	   \endcode
	 * @see ALLLoadBalancer::readXML() for the settings of the ALL load balancer.
	 */
	void readXML(XMLfileUnits& xmlconfig) override;

	// documentation see base class (DomainDecompBase.h)
	double getBoundingBoxMin(int dimension, Domain* domain) override;

	// documentation see base class (DomainDecompBase.h)
	double getBoundingBoxMax(int dimension, Domain* domain) override;

	// documentation see base class (DomainDecompMPIBase.h)
	DomainBox getDomainBox(Domain *domain) override;

	void balanceAndExchange(double lastTraversalTime, bool forceRebalancing, ParticleContainer* moleculeContainer,
							Domain* domain) override;

	// returns a vector of the neighbour ranks in x y and z direction (only neighbours connected by an area to local
	// area)
	std::vector<int> getNeighbourRanks() override {
		throw std::runtime_error("GeneralDomainDecomposition::getNeighbourRanks() not yet implemented");
	}

	// documentation see base class (DomainDecompBase.h)
	std::vector<int> getNeighbourRanksFullShell() override {
		throw std::runtime_error("GeneralDomainDecomposition::getNeighbourRanksFullShell() not yet implemented");
	}

	// documentation see base class (DomainDecompBase.h)
	void prepareNonBlockingStage(bool forceRebalancing, ParticleContainer* moleculeContainer, Domain* domain,
								 unsigned int stageNumber) override {
		throw std::runtime_error("GeneralDomainDecomposition::prepareNonBlockingStage() not yet implemented");
	}

	// documentation see base class (DomainDecompBase.h)
	void finishNonBlockingStage(bool forceRebalancing, ParticleContainer* moleculeContainer, Domain* domain,
								unsigned int stageNumber) override {
		throw std::runtime_error("GeneralDomainDecomposition::prepareNonBlockingStage() not yet implemented");
	}

	// documentation see base class (DomainDecompBase.h)
	bool queryBalanceAndExchangeNonBlocking(bool forceRebalancing, ParticleContainer* moleculeContainer, Domain* domain,
											double etime) override {
		throw std::runtime_error(
			"GeneralDomainDecomposition::queryBalanceAndExchangeNonBlocking() not yet implemented");
	}

	std::vector<CommunicationPartner> getNeighboursFromHaloRegion(Domain* domain, const HaloRegion& haloRegion,
																  double cutoff) override {
		throw std::runtime_error("GeneralDomainDecomposition::getNeighboursFromHaloRegion() not yet implemented");
	}
private:

    /**
	 * Method that initializes the ALLLoadBalancer
	 * @throws MARDYN_EXIT if the programme was compiled without ALL
	 */
	void initializeALLLoadBalancer();
	
	/**
	 * Creates a new MPI communicator with topology information added.
	 * @throws MARDYN_EXIT if MPI communication problems or invalid _gridSize
	 */
	void initMPIGridDims();

	/**
	 * Returns the coefficient of variation (CV), also known as relative standard deviation (RSD).
	 * The coefficient of variation is calculated by dividing the standard deviation by the mean
	 * @param data array of double
	 * @param size size of array
	 * @return coefficient of variation
	 */
	double getCV(double* data, const int size) const noexcept;
	
	/** 
	 * Returns the maximum divided by the minimum of an array.
	 * @param data array of double
	 * @param size size of array
	 * @return maximum divided by minimum
	 */
	double getMaxdivMin(double* data, const int size) const noexcept; 

	/**
	 * Initializes communication partners
	 * @param moleculeContainer
	 * @param domain
	 */
	void initCommunicationPartners(Domain* domain, ParticleContainer* moleculeContainer);

	/**
	 * Calculate new distribution on process and migrate accordingly.
	 * @param lastTraversalTime time of last calculation
	 * @param domain
	 * @param particleContainer
	 */
	void rebalance(double lastTraversalTime, ParticleContainer* moleculeContainer, Domain* domain);

	/**
	 * Exchanges leaving and halo particles without rebalancing.
	 * @param moleculeContainer
	 * @param domain
	 */
	void exchangeWithoutRebalancing(ParticleContainer* moleculeContainer, Domain* domain);

	/**
	 * Exchange the particles, s.t., particles are within the particleContainer of the process they belong to.
	 * This function will rebuild the particleContainer.
	 * @param domain
	 * @param particleContainer
	 * @param newLocalDomain new local subdomain
	 */
	void migrateParticles(Domain* domain, ParticleContainer* particleContainer, DomainBox newLocalDomain);

	/**
	 * Check, based on the specified settings, whether rebalancing should be carried out in the specified iteration
	 * @param step current step of the simulation
	 */
	bool checkRebalancing(size_t step) const noexcept;
	
	/**
	 * Checks, based on available parameters (e.g. lastTraversalTime), whether rebalancing appears to be sensible. 
	 * This function uses the _imbalanceThresholdMode value internally to decide which method to use for the assessment. 
	 * This value, along with other values required for the assessment, is set via the settings.  
	 * If the _imbalanceThresholdMode value is 0, True is always returned. 
	 * For value 1, the coefficient of variation of all lastTraversalTime values is compared with the threshold (_imbalanceThresholdCV).
	 *  -> Using the getCV helper function
	 *  -> Note: The coefficient of variation was preferred over the standard deviation, as it is relative to the lastTraversalTime and is therefore a unitless quantity. 
	 * For value 2, the maximum divided by the minimum of all lastTraversalTime values is compared with the threshold (_imbalanceThresholdMinMax).
	 *  -> Using the getMaxdivMin helper function
	 * @param lastTraversalTime
	 * @throws MARDYN_EXIT if MPI communication problems
	 * @return True if rebalancing appears sensible or if no method of classification is enabled. 
	 */
	bool checkNeedRebalance(double lastTraversalTime);

	/**
	 * Checks whether a proposed new domain decomposition is sensible. 
	 * To this end, the function compares the proposed decomposition with the current and previous ones. 
	 *  -> Using the domainDecompositionPercentageOfRepeatedChanges helper function
	 * The function builds a global view of the domain decomposition for the specified objective.
	 * @param proposedLocalDomain new proposed subdomain
	 * @throws MARDYN_EXIT if MPI communication problems
	 * @return True if either the rebalance is sensible or the feature is disabled.
	 */
	bool checkForSensibleRebalance(const DomainBox& proposedLocalDomain);

	/**
	 * Can modify the proposed new domain decomposition according to user-defined methods.
	 * Currently, only the functionality provided by the latchToGridSize function is supported.
	 * @param proposedLocalDomain new proposed subdomain
	 * @return possibly modified proposed subdomain
	 */
	DomainBox reviseNewRebalance(DomainBox proposedLocalDomain) noexcept;

	/**
	 * Checks whether the data in _minimalDomainSize is valid.
	 * @throws MARDYN_EXIT if invalid minimum domain boundary settings
	 * @param minimalDomainBoundary minimal DomainSize in each dimension
	 */
	void checkMinimalDomainSize(double minimalDomainBoundary);
	
	/**
	 * Calculates the geometric similarity between the previous domain decomposition change and the current proposed domain decomposition change.
	 * Geometric similarity is a procedural similarity measure defined as the geometric intersection divided by the geometric union. 
	 * In this specific context, a value of 1 would mean that the proposed change is an undo of the preceding change. 
	 *
	 * The function first generates a geometric representation of the domain decomposition change by finding, for two consecutive domain decompositions, all intersections between two subdomains from different processes. 
	 * The geometries thus identified correspond to regions that were swapped during load balancing. 
	 * This is done, firstly, between the previous and current domain decompositions, and secondly, between the current and proposed domain decompositions.
	 * The geometric similarity is then calculated between these two domain decomposition changes
	 */
	double domainDecompositionPercentageOfRepeatedChanges() noexcept;

    // ------ private data members ------
	bool _cartCommunicatorCreated = false; // Indicates whether a communicator with topology information has already been created.
	
	int _imbalanceThresholdMode{0}; // 0 == disabled, 1 == Coefficient of variation (CV), 2 == MinMax 
	double _imbalanceThresholdCV{0};
	double _imbalanceThresholdMinMax{0};
	
	// Variables for storing the global view of the domain decompositions. 
	std::vector<DomainBox> _previousDomainDecomposition;
    std::vector<DomainBox> _currentDomainDecomposition;
	std::vector<DomainBox> _proposedDomainDecomposition;

	// These vectors are retained as private members for the
	// maximumRepeatedLoadChange feature to prevent repeated allocations.
	std::vector<double> _mpiBufferDomainDecomposition;
	std::vector<DomainBox> _previousDomainDecompositionChange; // between previous and current
    std::vector<DomainBox> _proposedDomainDecompositionChange; // between future and current
    
	double _maximumRepeatedLoadChange{1}; // represents a percentage, 1 == disabled

	DomainBox _localDomain{}; // The currently used local domain
	DomainBox _proposedLocalDomain{}; // The proposed version of the local domain used, without modifications

	// skin is extending the minimum domain size for _minimalDomainSize
	double _skin; //is passed upon instantiation; defined by ParticleContainer settings
	DomainPoint _skinDims;  
	std::vector<double> _minimalDomainSize = {0., 0., 0.};
	
	DomainPoint _domainLength;
	double _cutoffRadius;
	
	// Settings for the function checkRebalancing
	size_t _steps{0};
	size_t _rebuildFrequency{10000};
	size_t _initPhase{0};
	size_t _initFrequency{500};
	
	// the LoadBalancer used
	std::unique_ptr<LoadBalancer> _loadBalancer{nullptr};
	
	// Number of processes in each dimension of the MPI process grid
	DomainGridPoint _gridSize;
	// dimensions for latching grid
	std::optional<DomainPoint> _latchedGridSize;
	
	// Coordinate of the process in the MPI process grid
	DomainGridPoint _coords;
};
