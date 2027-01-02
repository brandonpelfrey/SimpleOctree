default:
	g++ main.cpp -O3 -o octree
test:
	g++ test_octree.cpp -O2 -Wall -Wextra -o test_octree && ./test_octree
clean:
	@rm -f octree test_octree
