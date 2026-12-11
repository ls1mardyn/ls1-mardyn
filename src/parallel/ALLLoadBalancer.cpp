/**
 * @file ALLLoadBalancer.cpp
 * @author seckler
 * @date 04.06.19
 */

#include "ALLLoadBalancer.h"
ALLLoadBalancer::ALLLoadBalancer(std::array<double, 3> boxMin, std::array<double, 3> boxMax, double gamma,
								 MPI_Comm comm, std::array<size_t, 3> globalSize,
								 std::array<size_t, 3> localCoordinates,
								 std::array<double, 3> minimalPartitionSize)
	: _all(ALL::LB_t::STAGGERED, 3 /*dim*/, gamma),
	  _minimalPartitionSize(minimalPartitionSize),
	  _coversWholeDomain{globalSize[0] == 1, globalSize[1] == 1, globalSize[2] == 1} {
	std::vector<int> global_size{static_cast<int>(globalSize[0]), static_cast<int>(globalSize[1]),
								 static_cast<int>(globalSize[2])};
	std::vector<int> coords{static_cast<int>(localCoordinates[0]), static_cast<int>(localCoordinates[1]),
							static_cast<int>(localCoordinates[2])};
	_all.setProcGridParams(coords, global_size);
	_all.setMinDomainSize(std::vector<double>(_minimalPartitionSize.begin(), _minimalPartitionSize.end()));
	_all.setCommunicator(comm);
	_all.setup();

	std::vector<Point> points;
	points.emplace_back(3, boxMin.data());
	points.emplace_back(3, boxMax.data());
	_all.setVertices(points);
}
std::tuple<std::array<double, 3>, std::array<double, 3>> ALLLoadBalancer::rebalance(double work) {
	_all.setWork(work);
	_all.balance();
	auto resultVertices = _all.getVertices();
	std::array<double, 3> boxMin{resultVertices[0][0], resultVertices[0][1], resultVertices[0][2]};
	std::array<double, 3> boxMax{resultVertices[1][0], resultVertices[1][1], resultVertices[1][2]};
	_all.setVertices(resultVertices);
	return std::make_tuple(boxMin, boxMax);
}
