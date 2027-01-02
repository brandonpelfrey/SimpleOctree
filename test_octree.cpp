#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

#include "Octree.h"

using namespace brandonpelfrey;

namespace {

struct SimpleRng {
	unsigned int state;
	explicit SimpleRng(unsigned int seed) : state(seed) { }
	unsigned int nextU32() {
		state = state * 1664525u + 1013904223u;
		return state;
	}
	float nextRange(float lo, float hi) {
		const float u = static_cast<float>(nextU32() >> 8) * (1.0f / 16777216.0f);
		return lo + (hi - lo) * u;
	}
	Vec3 nextVec3(float lo, float hi) {
		const float x = nextRange(lo, hi);
		const float y = nextRange(lo, hi);
		const float z = nextRange(lo, hi);
		return Vec3(x, y, z);
	}
};

static bool pointInBox(const Vec3& p, const Vec3& bmin, const Vec3& bmax) {
	return p.x >= bmin.x && p.y >= bmin.y && p.z >= bmin.z &&
	       p.x <= bmax.x && p.y <= bmax.y && p.z <= bmax.z;
}

static void fail(const char* msg) {
	std::fprintf(stderr, "FAIL: %s\n", msg);
	std::exit(1);
}

static void checkQueryMatchesBruteForce(Octree& tree, const std::vector<OctreePoint>& pts,
		const Vec3& bmin, const Vec3& bmax, const char* label) {
	std::vector<OctreePoint*> got;
	tree.getPointsInsideBox(bmin, bmax, got);

	std::vector<std::size_t> gotIdx;
	gotIdx.reserve(got.size());
	for(std::size_t i = 0; i < got.size(); ++i) {
		gotIdx.push_back(static_cast<std::size_t>(got[i] - &pts[0]));
	}
	std::sort(gotIdx.begin(), gotIdx.end());

	std::vector<std::size_t> refIdx;
	for(std::size_t i = 0; i < pts.size(); ++i) {
		if(pointInBox(pts[i].getPosition(), bmin, bmax)) {
			refIdx.push_back(i);
		}
	}

	if(gotIdx != refIdx) {
		std::fprintf(stderr, "FAIL [%s]: got %lu hits, expected %lu hits\n",
				label,
				static_cast<unsigned long>(gotIdx.size()),
				static_cast<unsigned long>(refIdx.size()));
		std::exit(1);
	}
}

static void testEmptyAndSingleLeaf() {
	Octree emptyTree(Vec3(0.f, 0.f, 0.f), Vec3(1.f, 1.f, 1.f));
	if(!emptyTree.isLeafNode()) fail("empty tree must be a leaf");
	std::vector<OctreePoint*> res;
	emptyTree.getPointsInsideBox(Vec3(-1.f, -1.f, -1.f), Vec3(1.f, 1.f, 1.f), res);
	if(!res.empty()) fail("empty tree returned points");

	OctreePoint oobPt(Vec3(10.f, 10.f, 10.f));
	emptyTree.insert(&oobPt);
	if(!emptyTree.isLeafNode()) fail("single-point tree must remain a leaf");
	emptyTree.getPointsInsideBox(Vec3(9.f, 9.f, 9.f), Vec3(11.f, 11.f, 11.f), res);
	if(res.size() != 1 || res[0] != &oobPt) fail("single-leaf out-of-bounds point not found");
	res.clear();
	emptyTree.getPointsInsideBox(Vec3(-1.f, -1.f, -1.f), Vec3(1.f, 1.f, 1.f), res);
	if(!res.empty()) fail("single-leaf query outside point should be empty");
}

static void testOctantAndAxisOverlapMasks() {
	Octree tree(Vec3(0.f, 0.f, 0.f), Vec3(1.f, 1.f, 1.f));
	std::vector<OctreePoint> pts;
	pts.reserve(8);
	for(int i = 0; i < 8; ++i) {
		const float x = (i & 4) ? 0.5f : -0.5f;
		const float y = (i & 2) ? 0.5f : -0.5f;
		const float z = (i & 1) ? 0.5f : -0.5f;
		pts.push_back(OctreePoint(Vec3(x, y, z)));
		if(tree.getOctantContainingPoint(pts.back().getPosition()) != i) {
			fail("getOctantContainingPoint mismatch");
		}
	}
	for(std::size_t i = 0; i < pts.size(); ++i) {
		tree.insert(&pts[i]);
	}
	if(tree.isLeafNode()) fail("8-point tree must not be a leaf");
	if(tree.getOctantContainingPoint(Vec3(0.f, 0.f, 0.f)) != 7) {
		fail("origin boundary must map to octant 7");
	}

	// Query each half-space and each octant individually
	checkQueryMatchesBruteForce(tree, pts, Vec3(0.25f, -1.f, -1.f), Vec3(1.f, 1.f, 1.f), "mask +x");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-1.f, -1.f, -1.f), Vec3(-0.25f, 1.f, 1.f), "mask -x");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-1.f, 0.25f, -1.f), Vec3(1.f, 1.f, 1.f), "mask +y");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-1.f, -1.f, -1.f), Vec3(1.f, -0.25f, 1.f), "mask -y");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-1.f, -1.f, 0.25f), Vec3(1.f, 1.f, 1.f), "mask +z");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-1.f, -1.f, -1.f), Vec3(1.f, 1.f, -0.25f), "mask -z");

	// Query outside each of the 6 root faces
	checkQueryMatchesBruteForce(tree, pts, Vec3(1.5f, -1.f, -1.f), Vec3(2.f, 1.f, 1.f), "oob +x");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-2.f, -1.f, -1.f), Vec3(-1.5f, 1.f, 1.f), "oob -x");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-1.f, 1.5f, -1.f), Vec3(1.f, 2.f, 1.f), "oob +y");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-1.f, -2.f, -1.f), Vec3(1.f, -1.5f, 1.f), "oob -y");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-1.f, -1.f, 1.5f), Vec3(1.f, 1.f, 2.f), "oob +z");
	checkQueryMatchesBruteForce(tree, pts, Vec3(-1.f, -1.f, -2.f), Vec3(1.f, 1.f, -1.5f), "oob -z");
}

static void testOutOfBoundsGuardAndNaN() {
	// An out-of-bounds point in an interior tree must NOT be falsely collected
	// when a query box completely covers the octant it resides in.
	Octree tree(Vec3(0.f, 0.f, 0.f), Vec3(1.f, 1.f, 1.f));
	OctreePoint pts[4];
	pts[0].setPosition(Vec3(-0.5f, -0.5f, -0.5f));
	pts[1].setPosition(Vec3(0.5f, 0.5f, 0.5f));
	pts[2].setPosition(Vec3(10.f, 0.5f, 0.5f));
	pts[3].setPosition(Vec3(0.25f, 0.25f, 0.25f));
	for(int i = 0; i < 4; ++i) tree.insert(&pts[i]);

	std::vector<OctreePoint*> res;
	tree.getPointsInsideBox(Vec3(-0.1f, -0.1f, -0.1f), Vec3(1.1f, 1.1f, 1.1f), res);
	if(res.size() != 2) fail("out-of-bounds point leaked into contained octant query");
	for(std::size_t i = 0; i < res.size(); ++i) {
		if(res[i] == &pts[2]) fail("out-of-bounds point returned by in-bounds query");
	}

	// Query completely outside root bounds must prune even with out-of-bounds point stored
	res.clear();
	tree.getPointsInsideBox(Vec3(9.f, 0.f, 0.f), Vec3(11.f, 1.f, 1.f), res);
	if(!res.empty()) fail("query outside root box returned points");

	// NaN point coordinate must also disable contained-subtree fast path
	Octree nanTree(Vec3(0.f, 0.f, 0.f), Vec3(1.f, 1.f, 1.f));
	const float qnan = std::numeric_limits<float>::quiet_NaN();
	OctreePoint npts[3];
	npts[0].setPosition(Vec3(-0.5f, -0.5f, -0.5f));
	npts[1].setPosition(Vec3(0.5f, 0.5f, 0.5f));
	npts[2].setPosition(Vec3(qnan, -0.5f, -0.5f));
	for(int i = 0; i < 3; ++i) nanTree.insert(&npts[i]);
	res.clear();
	nanTree.getPointsInsideBox(Vec3(-2.f, -2.f, -2.f), Vec3(2.f, 2.f, 2.f), res);
	if(res.size() != 3) fail("NaN point handling changed on full query");
}

static void testUniformAndCopy() {
	SimpleRng rng(0x51a70c73u);
	const std::size_t N = 20000;
	std::vector<OctreePoint> pts;
	pts.reserve(N);
	Octree tree(Vec3(0.f, 0.f, 0.f), Vec3(1.f, 1.f, 1.f));
	for(std::size_t i = 0; i < N; ++i) {
		pts.push_back(OctreePoint(rng.nextVec3(-1.f, 1.f)));
	}
	for(std::size_t i = 0; i < N; ++i) {
		tree.insert(&pts[i]);
	}

	// Random small, medium, large, full-root, degenerate, and inverted boxes
	for(int q = 0; q < 200; ++q) {
		const Vec3 c = rng.nextVec3(-0.9f, 0.9f);
		const float hw = (q % 3 == 0) ? 0.05f : ((q % 3 == 1) ? 0.25f : 0.65f);
		const Vec3 h(hw, hw, hw);
		checkQueryMatchesBruteForce(tree, pts, c - h, c + h, "uniform random");
	}
	checkQueryMatchesBruteForce(tree, pts, Vec3(-2.f, -2.f, -2.f), Vec3(2.f, 2.f, 2.f), "full root collectAll");
	checkQueryMatchesBruteForce(tree, pts, Vec3(0.5f, 0.5f, 0.5f), Vec3(-0.5f, -0.5f, -0.5f), "inverted box");
	checkQueryMatchesBruteForce(tree, pts, Vec3(0.f, 0.f, 0.f), Vec3(0.f, 0.f, 0.f), "degenerate box");

	// Copy constructor produces an independent valid tree
	Octree copy(tree);
	checkQueryMatchesBruteForce(copy, pts, Vec3(-0.3f, -0.3f, -0.3f), Vec3(0.3f, 0.3f, 0.3f), "copy ctor");
}

static void testDeepClusteredAndNonPow2() {
	// Deep multi-level split with two very close points
	Octree deepTree(Vec3(0.f, 0.f, 0.f), Vec3(1.f, 1.f, 1.f));
	std::vector<OctreePoint> dpts;
	dpts.reserve(2);
	dpts.push_back(OctreePoint(Vec3(0.25f, -0.5f, 0.75f)));
	dpts.push_back(OctreePoint(Vec3(0.25f + 1e-5f, -0.5f + 1e-5f, 0.75f + 1e-5f)));
	deepTree.insert(&dpts[0]);
	deepTree.insert(&dpts[1]);
	checkQueryMatchesBruteForce(deepTree, dpts, Vec3(0.249f, -0.501f, 0.749f), Vec3(0.250005f, -0.499995f, 0.750005f), "deep split 1");
	checkQueryMatchesBruteForce(deepTree, dpts, Vec3(0.249f, -0.501f, 0.749f), Vec3(0.251f, -0.499f, 0.751f), "deep split both");

	// Non-power-of-2 root with exact split-plane points
	const Vec3 orig(0.3f, -0.7f, 0.13f);
	const Vec3 half(1.3f, 0.9f, 1.7f);
	Octree npTree(orig, half);
	SimpleRng rng(0x12345678u);
	std::vector<OctreePoint> npts;
	npts.reserve(5000);
	for(std::size_t i = 0; i < 5000; ++i) {
		const float x = rng.nextRange(orig.x - half.x * 0.99f, orig.x + half.x * 0.99f);
		const float y = rng.nextRange(orig.y - half.y * 0.99f, orig.y + half.y * 0.99f);
		const float z = rng.nextRange(orig.z - half.z * 0.99f, orig.z + half.z * 0.99f);
		npts.push_back(OctreePoint(Vec3(x, y, z)));
	}
	npts[0].setPosition(orig);
	npts[1].setPosition(Vec3(orig.x, orig.y - 0.1f, orig.z + 0.1f));
	for(std::size_t i = 0; i < npts.size(); ++i) npTree.insert(&npts[i]);

	checkQueryMatchesBruteForce(npTree, npts, orig, orig, "non-pow2 exact origin");
	checkQueryMatchesBruteForce(npTree, npts, orig - Vec3(0.5f, 0.5f, 0.5f), orig, "non-pow2 split lo");
	checkQueryMatchesBruteForce(npTree, npts, orig, orig + Vec3(0.5f, 0.5f, 0.5f), "non-pow2 split hi");
	for(int q = 0; q < 50; ++q) {
		const float cx = rng.nextRange(orig.x - half.x, orig.x + half.x);
		const float cy = rng.nextRange(orig.y - half.y, orig.y + half.y);
		const float cz = rng.nextRange(orig.z - half.z, orig.z + half.z);
		const Vec3 c(cx, cy, cz);
		const Vec3 h(0.3f, 0.3f, 0.3f);
		checkQueryMatchesBruteForce(npTree, npts, c - h, c + h, "non-pow2 random");
	}
}

} // namespace

int main() {
	testEmptyAndSingleLeaf();
	testOctantAndAxisOverlapMasks();
	testOutOfBoundsGuardAndNaN();
	testUniformAndCopy();
	testDeepClusteredAndNonPow2();
	std::printf("PASS: all SimpleOctree regression tests passed\n");
	return 0;
}
