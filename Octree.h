#ifndef Octree_H
#define Octree_H

#include <cstddef>
#include <vector>
#include "OctreePoint.h"

namespace brandonpelfrey {

	/**!
	 *
	 */
	class Octree {
		// Each interior node allocates one GroupMasks (2 bytes, hot during traversal)
		// and one GroupSlots (8 contiguous child slots) at matching vector indices.
		// Keeping masks separate from the 64-byte slot block lets empty or pruned
		// groups exit without fetching the slot array and avoids per-node heap churn.
		struct GroupMasks {
			unsigned char internalMask; // bit i set iff child i is an interior node
			unsigned char leafMask;     // bit i set iff child i holds a leaf point

			GroupMasks() : internalMask(0), leafMask(0) { }
		};

		struct GroupSlots {
			union {
				OctreePoint *data;
				std::size_t childGroup;
			} slots[8];

			GroupSlots() {
				for(int i=0; i<8; ++i)
					slots[i].data = NULL;
			}
		};

		// Physical position/size. This implicitly defines the bounding
		// box of this node.
		Vec3 origin;         //! The physical center of this node
		Vec3 halfDimension;  //! Half the width/height/depth of this node
		Vec3 rootMin;        //! Cached origin - halfDimension
		Vec3 rootMax;        //! Cached origin + halfDimension

		// When the tree has at most one point (masks.empty()), it lives in data.
		// Once split, interior groups live in flat vectors owned by the root so
		// destruction frees the entire tree in O(1) without recursive deletes.
		OctreePoint *data;
		bool allPointsInsideBounds;
		std::vector<GroupMasks> masks;
		std::vector<GroupSlots> groups;

		/*
				Children follow a predictable pattern to make accesses simple.
				Here, - means less than 'origin' in that dimension, + means greater than.
				child:	0 1 2 3 4 5 6 7
				x:      - - - - + + + +
				y:      - - + + - - + +
				z:      - + - + - + - +
		 */

		static int octantFor(const Vec3& nodeOrigin, const Vec3& point) {
			int oct = 0;
			if(point.x >= nodeOrigin.x) oct |= 4;
			if(point.y >= nodeOrigin.y) oct |= 2;
			if(point.z >= nodeOrigin.z) oct |= 1;
			return oct;
		}

		static Vec3 childOriginFor(const Vec3& nodeOrigin, const Vec3& childHalf, int oct) {
			Vec3 c = nodeOrigin;
			c.x += (oct & 4) ? childHalf.x : -childHalf.x;
			c.y += (oct & 2) ? childHalf.y : -childHalf.y;
			c.z += (oct & 1) ? childHalf.z : -childHalf.z;
			return c;
		}

		// Given an interior node whose bounding box overlaps [bmin, bmax], compute
		// the 8-bit mask of child octants whose half-spaces overlap [bmin, bmax].
		static unsigned int childOverlapMask(const Vec3& nodeOrigin, const Vec3& bmin, const Vec3& bmax) {
			unsigned int mask = 0xFFu;
			if(nodeOrigin.x < bmin.x) mask &= 0xF0u;
			if(nodeOrigin.x > bmax.x) mask &= 0x0Fu;
			if(nodeOrigin.y < bmin.y) mask &= 0xCCu;
			if(nodeOrigin.y > bmax.y) mask &= 0x33u;
			if(nodeOrigin.z < bmin.z) mask &= 0xAAu;
			if(nodeOrigin.z > bmax.z) mask &= 0x55u;
			return mask;
		}

		std::size_t allocGroup() {
			const std::size_t idx = masks.size();
			masks.push_back(GroupMasks());
			groups.push_back(GroupSlots());
			return idx;
		}

		// Iteratively split until oldPoint and newPoint land in distinct octants.
		void separateLeaves(std::size_t groupIdx, Vec3 curOrigin, Vec3 curHalf,
				OctreePoint *oldPoint, const Vec3& oldPos,
				OctreePoint *newPoint, const Vec3& newPos) {
			for(;;) {
				const int oldOct = octantFor(curOrigin, oldPos);
				const int newOct = octantFor(curOrigin, newPos);
				if(oldOct != newOct) {
					groups[groupIdx].slots[oldOct].data = oldPoint;
					groups[groupIdx].slots[newOct].data = newPoint;
					masks[groupIdx].leafMask = static_cast<unsigned char>((1u << oldOct) | (1u << newOct));
					return;
				}
				const std::size_t nextGroup = allocGroup();
				groups[groupIdx].slots[oldOct].childGroup = nextGroup;
				masks[groupIdx].internalMask = static_cast<unsigned char>(1u << oldOct);

				curHalf = curHalf * .5f;
				curOrigin = childOriginFor(curOrigin, curHalf, oldOct);
				groupIdx = nextGroup;
			}
		}

		// Append all points under a subtree known to lie completely inside [bmin, bmax].
		void collectAll(std::size_t groupIdx, std::vector<OctreePoint*>& results) const {
			const GroupMasks m = masks[groupIdx];
			unsigned int mask = static_cast<unsigned int>(m.internalMask | m.leafMask);
			if(mask == 0u) return;
			const GroupSlots& g = groups[groupIdx];
			for(int i=0; mask != 0u; ++i, mask >>= 1) {
				if(!(mask & 1u)) continue;
				const unsigned char bit = static_cast<unsigned char>(1u << i);
				if(m.internalMask & bit) {
					collectAll(g.slots[i].childGroup, results);
				} else {
					results.push_back(g.slots[i].data);
				}
			}
		}

		// Fallback traversal when at least one inserted point lay outside [rootMin, rootMax]:
		// every candidate leaf must still be tested against [bmin, bmax].
		void queryGroupUnbounded(std::size_t groupIdx, const Vec3& nodeOrigin, const Vec3& nodeHalf,
				const Vec3& bmin, const Vec3& bmax, std::vector<OctreePoint*>& results) const {
			const GroupMasks m = masks[groupIdx];
			unsigned int mask = childOverlapMask(nodeOrigin, bmin, bmax) &
				static_cast<unsigned int>(m.internalMask | m.leafMask);
			if(mask == 0u) return;

			const GroupSlots& g = groups[groupIdx];
			const Vec3 childHalf = nodeHalf * .5f;
			for(int i=0; mask != 0u; ++i, mask >>= 1) {
				if(!(mask & 1u)) continue;
				const unsigned char bit = static_cast<unsigned char>(1u << i);
				if(m.internalMask & bit) {
					queryGroupUnbounded(g.slots[i].childGroup,
							childOriginFor(nodeOrigin, childHalf, i), childHalf,
							bmin, bmax, results);
				} else {
					OctreePoint *pt = g.slots[i].data;
					const Vec3& p = pt->getPosition();
					if(p.x>bmax.x || p.y>bmax.y || p.z>bmax.z) continue;
					if(p.x<bmin.x || p.y<bmin.y || p.z<bmin.z) continue;
					results.push_back(pt);
				}
			}
		}

		// Exact-interval traversal when all inserted points lie in [rootMin, rootMax].
		// Because insert routes points by exact split planes (nodeOrigin), every point in
		// child i satisfies clo <= p <= chi; if [clo, chi] lies inside [bmin, bmax], we
		// collect without dereferencing OctreePoint::position.
		void queryGroupBounded(std::size_t groupIdx, const Vec3& nodeOrigin, const Vec3& nodeHalf,
				const Vec3& lo, const Vec3& hi,
				const Vec3& bmin, const Vec3& bmax, std::vector<OctreePoint*>& results) const {
			const GroupMasks m = masks[groupIdx];
			unsigned int mask = childOverlapMask(nodeOrigin, bmin, bmax) &
				static_cast<unsigned int>(m.internalMask | m.leafMask);
			if(mask == 0u) return;

			const GroupSlots& g = groups[groupIdx];
			const Vec3 childHalf = nodeHalf * .5f;
			for(int i=0; mask != 0u; ++i, mask >>= 1) {
				if(!(mask & 1u)) continue;
				const Vec3 clo(
					(i & 4) ? nodeOrigin.x : lo.x,
					(i & 2) ? nodeOrigin.y : lo.y,
					(i & 1) ? nodeOrigin.z : lo.z
				);
				const Vec3 chi(
					(i & 4) ? hi.x : nodeOrigin.x,
					(i & 2) ? hi.y : nodeOrigin.y,
					(i & 1) ? hi.z : nodeOrigin.z
				);
				const unsigned char bit = static_cast<unsigned char>(1u << i);
				const bool contained =
					(clo.x >= bmin.x && chi.x <= bmax.x &&
					 clo.y >= bmin.y && chi.y <= bmax.y &&
					 clo.z >= bmin.z && chi.z <= bmax.z);
				if(m.internalMask & bit) {
					if(contained) {
						collectAll(g.slots[i].childGroup, results);
					} else {
						queryGroupBounded(g.slots[i].childGroup,
								childOriginFor(nodeOrigin, childHalf, i), childHalf,
								clo, chi, bmin, bmax, results);
					}
				} else {
					OctreePoint *pt = g.slots[i].data;
					if(contained) {
						results.push_back(pt);
					} else {
						const Vec3& p = pt->getPosition();
						if(p.x>bmax.x || p.y>bmax.y || p.z>bmax.z) continue;
						if(p.x<bmin.x || p.y<bmin.y || p.z<bmin.z) continue;
						results.push_back(pt);
					}
				}
			}
		}

		public:
		Octree(const Vec3& origin, const Vec3& halfDimension)
			: origin(origin), halfDimension(halfDimension),
			  rootMin(origin - halfDimension), rootMax(origin + halfDimension),
			  data(NULL), allPointsInsideBounds(true) {
			}

		Octree(const Octree& copy)
			: origin(copy.origin), halfDimension(copy.halfDimension),
			  rootMin(copy.rootMin), rootMax(copy.rootMax),
			  data(copy.data), allPointsInsideBounds(copy.allPointsInsideBounds),
			  masks(copy.masks), groups(copy.groups) {
			}

		~Octree() {
		}

		// Determine which octant of the tree would contain 'point'
		int getOctantContainingPoint(const Vec3& point) const {
			return octantFor(origin, point);
		}

		bool isLeafNode() const {
			return masks.empty();
		}

		void insert(OctreePoint* point) {
			const Vec3& newPos = point->getPosition();
			if(allPointsInsideBounds) {
				if(!(newPos.x >= rootMin.x && newPos.x <= rootMax.x &&
				     newPos.y >= rootMin.y && newPos.y <= rootMax.y &&
				     newPos.z >= rootMin.z && newPos.z <= rootMax.z)) {
					allPointsInsideBounds = false;
				}
			}

			// Root is still a leaf
			if(masks.empty()) {
				if(data == NULL) {
					data = point;
					return;
				}
				OctreePoint *oldPoint = data;
				data = NULL;
				const std::size_t rootGroup = allocGroup();
				separateLeaves(rootGroup, origin, halfDimension,
						oldPoint, oldPoint->getPosition(), point, newPos);
				return;
			}

			// Iteratively descend interior groups to the target leaf slot
			std::size_t groupIdx = 0;
			Vec3 curOrigin = origin;
			Vec3 curHalf = halfDimension;

			for(;;) {
				const int oct = octantFor(curOrigin, newPos);
				const unsigned char bit = static_cast<unsigned char>(1u << oct);

				if(masks[groupIdx].internalMask & bit) {
					curHalf = curHalf * .5f;
					curOrigin = childOriginFor(curOrigin, curHalf, oct);
					groupIdx = groups[groupIdx].slots[oct].childGroup;
					continue;
				}

				if(!(masks[groupIdx].leafMask & bit)) {
					groups[groupIdx].slots[oct].data = point;
					masks[groupIdx].leafMask |= bit;
					return;
				}

				// Leaf slot is occupied: promote it to an interior group and split
				OctreePoint *oldPoint = groups[groupIdx].slots[oct].data;
				masks[groupIdx].leafMask = static_cast<unsigned char>(masks[groupIdx].leafMask & ~bit);

				const std::size_t nextGroup = allocGroup();
				groups[groupIdx].slots[oct].childGroup = nextGroup;
				masks[groupIdx].internalMask |= bit;

				curHalf = curHalf * .5f;
				curOrigin = childOriginFor(curOrigin, curHalf, oct);
				separateLeaves(nextGroup, curOrigin, curHalf,
						oldPoint, oldPoint->getPosition(), point, newPos);
				return;
			}
		}

		// This is a really simple routine for querying the tree for points
		// within a bounding box defined by min/max points (bmin, bmax)
		// All results are pushed into 'results'
		void getPointsInsideBox(const Vec3& bmin, const Vec3& bmax, std::vector<OctreePoint*>& results) {
			if(masks.empty()) {
				if(data != NULL) {
					const Vec3& p = data->getPosition();
					if(p.x>bmax.x || p.y>bmax.y || p.z>bmax.z) return;
					if(p.x<bmin.x || p.y<bmin.y || p.z<bmin.z) return;
					results.push_back(data);
				}
			} else {
				if(rootMax.x<bmin.x || rootMax.y<bmin.y || rootMax.z<bmin.z) return;
				if(rootMin.x>bmax.x || rootMin.y>bmax.y || rootMin.z>bmax.z) return;
				if(allPointsInsideBounds) {
					if(rootMin.x >= bmin.x && rootMax.x <= bmax.x &&
					   rootMin.y >= bmin.y && rootMax.y <= bmax.y &&
					   rootMin.z >= bmin.z && rootMax.z <= bmax.z) {
						collectAll(0, results);
					} else {
						queryGroupBounded(0, origin, halfDimension, rootMin, rootMax, bmin, bmax, results);
					}
				} else {
					queryGroupUnbounded(0, origin, halfDimension, bmin, bmax, results);
				}
			}
		}

	};

}
#endif
