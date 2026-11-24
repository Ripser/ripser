/*

 Ripser: a lean C++ code for computation of Vietoris-Rips persistence barcodes

 MIT License

 Copyright (c) 2015–2021 Ulrich Bauer

 Permission is hereby granted, free of charge, to any person obtaining a copy
 of this software and associated documentation files (the "Software"), to deal
 in the Software without restriction, including without limitation the rights
 to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 copies of the Software, and to permit persons to whom the Software is
 furnished to do so, subject to the following conditions:

 The above copyright notice and this permission notice shall be included in all
 copies or substantial portions of the Software.

 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 SOFTWARE.

 You are under no obligation whatsoever to provide any bug fixes, patches, or
 upgrades to the features, functionality or performance of the source code
 ("Enhancements") to anyone; however, if you choose to make your Enhancements
 available either publicly, or directly to the author of this software, without
 imposing a separate written license agreement for such Enhancements, then you
 hereby grant the following license: a non-exclusive, royalty-free perpetual
 license to install, use, modify, prepare derivative works, incorporate into
 other computer software, distribute, and sublicense such enhancements or
 derivative works thereof, in binary and source code form.

*/

//#define USE_COEFFICIENTS

//#define INDICATE_PROGRESS
#define PRINT_PERSISTENCE_PAIRS

//#define USE_ROBINHOOD_HASHMAP

// Order the simplices edge-lexicographically: by their maximal edge in the edge order (by length,
// and then by decreasing index), then by dimension, and then by decreasing index. Without this
// option, they are ordered diam-lexicographically, as in Ripser: by diameter, then by dimension,
// and then by decreasing index.
//#define EDGE_LEXICOGRAPHIC

// Find apparent pairs by bounded scans over the vertices instead of enumerating facets and
// cofacets. In the edge-lexicographic order, the maximal facet of a simplex deletes its largest
// vertex outside the maximal edge, and its minimal cofacet with the same maximal edge adds the
// largest vertex joined to it by earlier edges only. Used in the edge-lexicographic order unless
// ENUMERATE_APPARENT_PAIRS is defined.
//#define SCAN_APPARENT_PAIRS

// In the edge-lexicographic order, the columns of each dimension are enumerated in the order in
// which they are reduced, so that they need no sorting: each simplex is obtained from the facet
// that deletes its smallest vertex outside the maximal edge. Define SORT_COLUMNS to enumerate and
// sort the columns as in the diam-lexicographic order instead.
//#define SORT_COLUMNS

// Print the work done in each dimension to stderr.
//#define COUNT_WORK

// In the edge-lexicographic order, generate the coboundary of each simplex lazily, in filtration
// order, instead of enumerating all cofacets and pushing them into the working column: first the
// cofacets with the same maximal edge, which add the vertices of the lune of the simplex in
// decreasing order, and then the other cofacets, whose maximal edges join a vertex of the simplex to
// a new vertex and are all distinct, by walking the neighbors of each vertex in the edge order. The
// working column merges these streams in a heap of their next cofacets.
//#define STREAM_COBOUNDARIES

// With STREAM_COBOUNDARIES, omit from the coboundaries the simplices that have a child, that is, a
// cofacet with the same maximal edge whose maximal facet is the simplex; these are the facets of
// the apparent pairs. They are never pivots, and omitting them changes neither the pivots nor the
// additions. A stream skips such a cofacet at once if its maximal edge comes before that of the top
// of the heap, and otherwise passes it on as a bound, which keeps the place of the stream in the
// heap and is dropped when it reaches the top; so the stream is advanced past the simplices with a
// child only as far as the reduction requires, and they cost no heap operations where avoidable.
//#define SKIP_SIMPLICES_WITH_CHILD

// With STREAM_COBOUNDARIES, check the stream of each column against the sorted enumeration of its
// cofacets (for testing).
//#define CHECK_STREAMS

// In the edge-lexicographic order, take as columns only the leaves of the forest of maximal facets
// that are not minimal children, instead of enumerating every simplex and testing it for an
// apparent pair. The simplices of each dimension that have a child are kept as the parents of the
// next dimension; the children of such a simplex add the vertices of its lune above all its
// residual vertices, a child has a child itself if and only if its added vertex is joined by an
// earlier edge to a larger such vertex, and the child adding the largest one is the minimal child.
// An edge is a column if it is not in the spanning tree and its lune is empty. The columns are
// then sorted. With at most 2^14 vertices, the columns of all dimensions are found in one
// depth-first pass over the forest with bitsets (see enumerate_critical_simplices).
//#define CRITICAL_COLUMNS

// The cofacet generator of the backward program (ripser-forest), for STREAM_COBOUNDARIES with
// SKIP_SIMPLICES_WITH_CHILD, which it implies. A coboundary added to the working column during the
// reduction starts after its pivot: the entries up to the pivot of the added column cancel, and the
// pivot itself cancels with that of the working column, which is therefore not pushed back. The
// cofacets in the step are found only when the stream gets there. The lists of the neighbors of
// the vertices are walked together, by increasing position, so that each is walked only as far as
// needed, and a stream that has walked WALK_STEPS entries without finding its next cofacet leaves
// a bound in the heap, which is refined when it reaches the top.
//#define FOREST_STREAMS
#ifndef WALK_STEPS
#define WALK_STEPS 16
#endif
#ifndef FIRST_BATCH
#define FIRST_BATCH 4
#endif
#ifndef MAX_BATCH
#define MAX_BATCH 64
#endif

// Engineering of the backward program for FOREST_STREAMS, which it implies: the heads of the
// streams are kept in a radix heap on the positions of their maximal edges instead of a binary
// heap; a stream walks at least a batch of entries before it leaves a bound, skipping simplices
// with a child in place, with batches of FIRST_BATCH entries doubled at each bound up to
// MAX_BATCH; and the lune of a simplex is found by scanning the rows of its vertices in the matrix
// of edge positions (from the largest vertex down, so that no sorting is needed) when that is
// shorter than walking the neighbors of a vertex by earlier edges. (The test for a child scans
// these rows in blocks that the compiler can vectorize in all builds.)
//#define FOREST_ENGINEERING
#ifdef FOREST_ENGINEERING
#ifndef FOREST_STREAMS
#define FOREST_STREAMS
#endif
#endif

#ifdef FOREST_STREAMS
#ifndef STREAM_COBOUNDARIES
#define STREAM_COBOUNDARIES
#endif
#ifndef SKIP_SIMPLICES_WITH_CHILD
#define SKIP_SIMPLICES_WITH_CHILD
#endif
#endif

#ifdef CRITICAL_COLUMNS
#define RANKED_NEIGHBORS
#define LUNE_MAX
#endif
#ifdef STREAM_COBOUNDARIES
#define RANKED_NEIGHBORS
#ifdef SKIP_SIMPLICES_WITH_CHILD
#define LUNE_MAX
#endif
#endif

#ifdef EDGE_LEXICOGRAPHIC
#ifndef ENUMERATE_APPARENT_PAIRS
#define SCAN_APPARENT_PAIRS
#endif
#if !defined(SORT_COLUMNS) && !defined(CRITICAL_COLUMNS)
#define ENUMERATE_COLUMNS_IN_ORDER
#endif
#endif

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iterator>
#include <numeric>
#include <queue>
#include <sstream>
#include <type_traits>
#include <unordered_map>

#ifdef USE_ROBINHOOD_HASHMAP

#include "robin-hood-hashing/src/include/robin_hood.h"

template <class Key, class T, class H, class E>
using hash_map = robin_hood::unordered_map<Key, T, H, E>;
template <class Key> using hash = robin_hood::hash<Key>;

#else

template <class Key, class T, class H, class E> using hash_map = std::unordered_map<Key, T, H, E>;
template <class Key> using hash = std::hash<Key>;

#endif

typedef float value_t;
typedef int64_t index_t;
typedef uint16_t coefficient_t;

#ifdef EDGE_LEXICOGRAPHIC
// Ripser computes with the positions of the edges in the edge order in place of their lengths.
// For these positions, the diameter of a simplex is the position of its maximal edge, and the
// diam-lexicographic order is the edge-lexicographic order. Vertices have diameter 0.
typedef uint32_t diameter_t;
#else
typedef value_t diameter_t;
#endif

#ifdef COUNT_WORK
// work per dimension of the columns, printed to stderr
struct work_count {
	size_t simplices = 0, apparent = 0, cleared = 0, columns = 0, sorted = 0, emergent = 0,
	       additions = 0, apparent_additions = 0, pushes = 0, bounds = 0;
};
#define COUNT_WORK_IN(dimension, counter, amount) (work[dimension].counter += (amount))
#else
#define COUNT_WORK_IN(dimension, counter, amount)
#endif

template <typename T> T max_value() {
	return std::numeric_limits<T>::has_infinity ? std::numeric_limits<T>::infinity()
	                                            : std::numeric_limits<T>::max();
}

template <typename T> T min_value() {
	return std::numeric_limits<T>::has_infinity ? -std::numeric_limits<T>::infinity()
	                                            : std::numeric_limits<T>::lowest();
}

#ifdef INDICATE_PROGRESS
static const std::chrono::milliseconds time_step(40);
#endif

static const std::string clear_line("\r\033[K");

static const size_t num_coefficient_bits = 8;

static const index_t max_simplex_index =
    (index_t(1) << (8 * sizeof(index_t) - 1 - num_coefficient_bits)) - 1;

void check_overflow(index_t i) {
	if
#ifdef USE_COEFFICIENTS
	    (i > max_simplex_index)
#else
	    (i < 0)
#endif
		throw std::overflow_error("simplex index " + std::to_string((uint64_t)i) +
		                          " in filtration is larger than maximum index " +
		                          std::to_string(max_simplex_index));
}

class binomial_coeff_table {
	std::vector<std::vector<index_t>> B;
	

public:
	binomial_coeff_table(index_t n, index_t k) : B(k + 1, std::vector<index_t>(n + 1, 0)) {
		for (index_t i = 0; i <= n; ++i) {
			B[0][i] = 1;
			for (index_t j = 1; j < std::min(i, k + 1); ++j)
				B[j][i] = B[j - 1][i - 1] + B[j][i - 1];
			if (i <= k) B[i][i] = 1;
			check_overflow(B[std::min(i >> 1, k)][i]);
		}
	}

	index_t operator()(index_t n, index_t k) const {
		assert(k < B.size() && n < B[k].size() && n >= k - 1);
		return B[k][n];
	}
};

bool is_prime(const coefficient_t n) {
	if (!(n & 1) || n < 2) return n == 2;
	for (coefficient_t p = 3; p <= n / p; p += 2)
		if (!(n % p)) return false;
	return true;
}

std::vector<coefficient_t> multiplicative_inverse_vector(const coefficient_t m) {
	std::vector<coefficient_t> inverse(m);
	inverse[1] = 1;
	// m = a * (m / a) + m % a
	// Multipying with inverse(a) * inverse(m % a):
	// 0 = inverse(m % a) * (m / a) + inverse(a)  (mod m)
	for (coefficient_t a = 2; a < m; ++a) inverse[a] = m - (inverse[m % a] * (m / a)) % m;
	return inverse;
}

#ifdef USE_COEFFICIENTS

struct entry_t {
	index_t index : 8 * sizeof(index_t) - num_coefficient_bits;
	coefficient_t coefficient : num_coefficient_bits;
	entry_t(index_t _index, coefficient_t _coefficient)
	    : index(_index), coefficient(_coefficient) {}
	entry_t(index_t _index) : index(_index), coefficient(0) {}
	entry_t() : index(0), coefficient(0) {}
};

static_assert(sizeof(entry_t) == sizeof(index_t), "size of entry_t is not the same as index_t");

entry_t make_entry(index_t i, coefficient_t c) { return entry_t(i, c); }
index_t get_index(const entry_t& e) { return e.index; }
index_t get_coefficient(const entry_t& e) { return e.coefficient; }
void set_coefficient(entry_t& e, const coefficient_t c) { e.coefficient = c; }

std::ostream& operator<<(std::ostream& stream, const entry_t& e) {
	stream << get_index(e) << ":" << get_coefficient(e);
	return stream;
}

#else

typedef index_t entry_t;
const index_t get_index(const entry_t& i) { return i; }
index_t get_coefficient(const entry_t& i) { return 1; }
entry_t make_entry(index_t _index, coefficient_t _value) { return entry_t(_index); }
void set_coefficient(entry_t& e, const coefficient_t c) {}

#endif

const entry_t& get_entry(const entry_t& e) { return e; }

typedef std::pair<diameter_t, index_t> diameter_index_t;
diameter_t get_diameter(const diameter_index_t& i) { return i.first; }
index_t get_index(const diameter_index_t& i) { return i.second; }

typedef std::pair<index_t, diameter_t> index_diameter_t;
index_t get_index(const index_diameter_t& i) { return i.first; }
diameter_t get_diameter(const index_diameter_t& i) { return i.second; }

struct diameter_entry_t : std::pair<diameter_t, entry_t> {
	using std::pair<diameter_t, entry_t>::pair;
	diameter_entry_t(diameter_t _diameter, index_t _index, coefficient_t _coefficient)
	    : diameter_entry_t(_diameter, make_entry(_index, _coefficient)) {}
	diameter_entry_t(const diameter_index_t& _diameter_index, coefficient_t _coefficient)
	    : diameter_entry_t(get_diameter(_diameter_index),
	                       make_entry(get_index(_diameter_index), _coefficient)) {}
	diameter_entry_t(const diameter_index_t& _diameter_index)
	    : diameter_entry_t(get_diameter(_diameter_index),
	                       make_entry(get_index(_diameter_index), 0)) {}
	diameter_entry_t(const index_t& _index) : diameter_entry_t(0, _index, 0) {}
};

const entry_t& get_entry(const diameter_entry_t& p) { return p.second; }
entry_t& get_entry(diameter_entry_t& p) { return p.second; }
const index_t get_index(const diameter_entry_t& p) { return get_index(get_entry(p)); }
const coefficient_t get_coefficient(const diameter_entry_t& p) {
	return get_coefficient(get_entry(p));
}
const diameter_t& get_diameter(const diameter_entry_t& p) { return p.first; }
void set_coefficient(diameter_entry_t& p, const coefficient_t c) {
	set_coefficient(get_entry(p), c);
}

template <typename Entry> struct greater_diameter_or_smaller_index_comp {
	bool operator()(const Entry& a, const Entry& b) {
		return greater_diameter_or_smaller_index(a, b);
	}
};

template <typename Entry> bool greater_diameter_or_smaller_index(const Entry& a, const Entry& b) {
	return (get_diameter(a) > get_diameter(b)) ||
	       ((get_diameter(a) == get_diameter(b)) && (get_index(a) < get_index(b)));
}

enum compressed_matrix_layout { LOWER_TRIANGULAR, UPPER_TRIANGULAR };

template <compressed_matrix_layout Layout, typename T = value_t> struct compressed_distance_matrix {
	std::vector<T> distances;
	std::vector<T*> rows;

	compressed_distance_matrix(std::vector<T>&& _distances)
	    : distances(std::move(_distances)), rows((1 + std::sqrt(1 + 8 * distances.size())) / 2) {
		assert(distances.size() == size() * (size() - 1) / 2);
		init_rows();
	}

	template <typename DistanceMatrix>
	compressed_distance_matrix(const DistanceMatrix& mat)
	    : distances(mat.size() * (mat.size() - 1) / 2), rows(mat.size()) {
		init_rows();

		for (size_t i = 1; i < size(); ++i)
			for (size_t j = 0; j < i; ++j) rows[i][j] = mat(i, j);
	}

	T operator()(const index_t i, const index_t j) const {
		if (Layout == LOWER_TRIANGULAR)
			return i == j ? 0 : i < j ? rows[j][i] : rows[i][j];
		else
			return i == j ? 0 : i > j ? rows[j][i] : rows[i][j];
	}

	size_t size() const { return rows.size(); }

	void init_rows() {
		if (Layout == LOWER_TRIANGULAR) {
			T* pointer = &distances[0];
			for (size_t i = 1; i < size(); ++i) {
				rows[i] = pointer;
				pointer += i;
			}
		} else {
			T* pointer = &distances[0] - 1;
			for (size_t i = 0; i < size() - 1; ++i) {
				rows[i] = pointer;
				pointer += size() - i - 2;
			}
		}
	}
};

typedef compressed_distance_matrix<LOWER_TRIANGULAR> compressed_lower_distance_matrix;
typedef compressed_distance_matrix<UPPER_TRIANGULAR> compressed_upper_distance_matrix;

template <typename T = value_t> struct sparse_matrix {
	typedef std::pair<index_t, T> neighbor_t;

	std::vector<std::vector<neighbor_t>> neighbors;

	index_t num_edges;

	sparse_matrix(std::vector<std::vector<neighbor_t>>&& _neighbors, index_t _num_edges)
	    : neighbors(std::move(_neighbors)), num_edges(_num_edges) {}

	template <typename DistanceMatrix>
	sparse_matrix(const DistanceMatrix& mat, const T threshold)
	    : neighbors(mat.size()), num_edges(0) {

		for (size_t i = 0; i < size(); ++i)
			for (size_t j = 0; j < size(); ++j)
				if (i != j) {
					auto d = mat(i, j);
					if (d <= threshold) {
						++num_edges;
						neighbors[i].push_back({j, d});
					}
				}
	}

	T operator()(const index_t i, const index_t j) const {
		auto neighbor =
		    std::lower_bound(neighbors[i].begin(), neighbors[i].end(), neighbor_t{j, 0});
		return (neighbor != neighbors[i].end() && neighbor->first == j) ? neighbor->second
		                                                               : max_value<T>();
	}

	size_t size() const { return neighbors.size(); }
};

typedef sparse_matrix<value_t> sparse_distance_matrix;

// The matrices that Ripser computes with: lengths, or positions in the edge order.
typedef compressed_distance_matrix<LOWER_TRIANGULAR, diameter_t> compressed_lower_diameter_matrix;
typedef sparse_matrix<diameter_t> sparse_diameter_matrix;

struct euclidean_distance_matrix {
	std::vector<std::vector<value_t>> points;

	euclidean_distance_matrix(std::vector<std::vector<value_t>>&& _points)
	    : points(std::move(_points)) {
		for (auto p : points) { assert(p.size() == points.front().size()); }
	}

	value_t operator()(const index_t i, const index_t j) const {
		assert(i < points.size());
		assert(j < points.size());
		return std::sqrt(std::inner_product(
		    points[i].begin(), points[i].end(), points[j].begin(), value_t(), std::plus<value_t>(),
		    [](value_t u, value_t v) { return (u - v) * (u - v); }));
	}

	size_t size() const { return points.size(); }
};

class union_find {
	std::vector<index_t> parent;
	std::vector<uint8_t> rank;

public:
	union_find(const index_t n) : parent(n), rank(n, 0) {
		for (index_t i = 0; i < n; ++i) parent[i] = i;
	}

	index_t find(index_t x) {
		index_t y = x, z;
		while ((z = parent[y]) != y) y = z;
		while ((z = parent[x]) != y) {
			parent[x] = y;
			x = z;
		}
		return z;
	}

	void link(index_t x, index_t y) {
		if ((x = find(x)) == (y = find(y))) return;
		if (rank[x] > rank[y])
			parent[y] = x;
		else {
			parent[x] = y;
			if (rank[x] == rank[y]) ++rank[y];
		}
	}
};

template <typename T> T begin(std::pair<T, T>& p) { return p.first; }
template <typename T> T end(std::pair<T, T>& p) { return p.second; }

template <typename ValueType> class compressed_sparse_matrix {
	std::vector<size_t> bounds;
	std::vector<ValueType> entries;

	typedef typename std::vector<ValueType>::iterator iterator;
	typedef std::pair<iterator, iterator> iterator_pair;

public:
	size_t size() const { return bounds.size(); }

	iterator_pair subrange(const index_t index) {
		return {entries.begin() + (index == 0 ? 0 : bounds[index - 1]),
		        entries.begin() + bounds[index]};
	}

	void append_column() { bounds.push_back(entries.size()); }

	void push_back(const ValueType e) {
		assert(0 < size());
		entries.push_back(e);
		++bounds.back();
	}
};

template <class Predicate>
index_t get_max(index_t top, const index_t bottom, const Predicate pred) {
	if (!pred(top)) {
		index_t count = top - bottom;
		while (count > 0) {
			index_t step = count >> 1, mid = top - step;
			if (!pred(mid)) {
				top = mid - 1;
				count -= step + 1;
			} else
				count = step;
		}
	}
	return top;
}

#ifdef EDGE_LEXICOGRAPHIC
struct edge_order {
	// the length and the vertices (the larger first) of the edge at each position; position 0
	// stands for the vertices
	std::vector<value_t> lengths;
	std::vector<std::pair<uint32_t, uint32_t>> edges;
	// the last position of an edge whose length is at most the threshold
	diameter_t threshold;
};
#endif

template <typename DistanceMatrix> class ripser {
	const DistanceMatrix dist;
	const index_t n, dim_max;
	const diameter_t threshold;
	const float ratio;
	const coefficient_t modulus;
	const binomial_coeff_table binomial_coeff;
	const std::vector<coefficient_t> multiplicative_inverse;
#ifdef EDGE_LEXICOGRAPHIC
	const edge_order order;
#endif
	mutable std::vector<diameter_entry_t> cofacet_entries;
	mutable std::vector<index_t> vertices;
#ifdef COUNT_WORK
	mutable std::vector<work_count> work;
#endif
#ifdef SCAN_APPARENT_PAIRS
	mutable std::vector<index_t> simplex_vertices, facet_vertices;
	mutable std::vector<std::vector<index_diameter_t>::const_reverse_iterator> neighbor_it,
	    neighbor_end;
#endif
#ifdef RANKED_NEIGHBORS
	// the neighbors of each vertex in the edge order, as entries (position << 32 | neighbor)
	std::vector<uint64_t> ranked_neighbors;
	std::vector<size_t> ranked_offset;
	// with at most 2^12 vertices, the positions of all edges in a square matrix, for lookups in
	// constant time and scans of contiguous rows (the maximal value for pairs that are not edges,
	// and on the diagonal)
	std::vector<diameter_t> rank_matrix;
#ifdef LUNE_MAX
	// per edge position, the largest vertex of the lune of the edge, -1 if it is empty, and -2 if it
	// is not yet known
	mutable std::vector<int32_t> lune_max;
#endif
#endif

	struct entry_hash {
		std::size_t operator()(const entry_t& e) const { return hash<index_t>()(::get_index(e)); }
	};

	struct equal_index {
		bool operator()(const entry_t& e, const entry_t& f) const {
			return ::get_index(e) == ::get_index(f);
		}
	};

	typedef hash_map<entry_t, size_t, entry_hash, equal_index> entry_hash_map;

public:
#ifdef EDGE_LEXICOGRAPHIC
	ripser(DistanceMatrix&& _dist, index_t _dim_max, edge_order&& _order, float _ratio,
	       coefficient_t _modulus)
	    : dist(std::move(_dist)), n(dist.size()),
	      dim_max(std::min(_dim_max, index_t(dist.size() - 2))), threshold(_order.threshold),
	      ratio(_ratio), modulus(_modulus), binomial_coeff(n, dim_max + 2),
	      multiplicative_inverse(multiplicative_inverse_vector(_modulus)),
	      order(std::move(_order)) {
#ifdef RANKED_NEIGHBORS
		init_ranked_neighbors();
#endif
	}

	value_t get_length(const diameter_t diameter) const { return order.lengths[diameter]; }
#else
	ripser(DistanceMatrix&& _dist, index_t _dim_max, value_t _threshold, float _ratio,
	       coefficient_t _modulus)
	    : dist(std::move(_dist)), n(dist.size()),
	      dim_max(std::min(_dim_max, index_t(dist.size() - 2))), threshold(_threshold),
	      ratio(_ratio), modulus(_modulus), binomial_coeff(n, dim_max + 2),
	      multiplicative_inverse(multiplicative_inverse_vector(_modulus)) {}

	value_t get_length(const diameter_t diameter) const { return diameter; }
#endif

	index_t get_max_vertex(const index_t idx, const index_t k, const index_t n) const {
		return get_max(n, k - 1, [&](index_t w) -> bool { return (binomial_coeff(w, k) <= idx); });
	}

	index_t get_edge_index(const index_t i, const index_t j) const {
		return binomial_coeff(i, 2) + j;
	}

	template <typename OutputIterator>
	OutputIterator get_simplex_vertices(index_t idx, const index_t dim, index_t n,
	                                    OutputIterator out) const {
		--n;
		for (index_t k = dim + 1; k > 1; --k) {
			n = get_max_vertex(idx, k, n);
			*out++ = n;
			idx -= binomial_coeff(n, k);
		}
		*out = idx;
		return out;
	}

	diameter_t compute_diameter(const index_t index, const index_t dim) const {
		diameter_t diam = min_value<diameter_t>();

		vertices.resize(dim + 1);
		get_simplex_vertices(index, dim, dist.size(), vertices.rbegin());

		for (index_t i = 0; i <= dim; ++i)
			for (index_t j = 0; j < i; ++j) {
				diam = std::max(diam, dist(vertices[i], vertices[j]));
			}
		return diam;
	}

	class simplex_coboundary_enumerator;

	class simplex_boundary_enumerator {
	private:
		index_t idx_below, idx_above, j, k;
		diameter_entry_t simplex;
		index_t dim;
		const coefficient_t modulus;
		const binomial_coeff_table& binomial_coeff;
		const ripser& parent;

	public:
		simplex_boundary_enumerator(const diameter_entry_t _simplex, const index_t _dim,
		                            const ripser& _parent)
		    : idx_below(get_index(_simplex)), idx_above(0), j(_parent.n - 1), k(_dim),
		      simplex(_simplex), modulus(_parent.modulus), binomial_coeff(_parent.binomial_coeff),
		      parent(_parent) {}

		simplex_boundary_enumerator(const index_t _dim, const ripser& _parent)
		    : simplex_boundary_enumerator(-1, _dim, _parent) {}

		void set_simplex(const diameter_entry_t _simplex, const index_t _dim) {
			idx_below = get_index(_simplex);
			idx_above = 0;
			j = parent.n - 1;
			k = _dim;
			simplex = _simplex;
			dim = _dim;
		}

		bool has_next() { return (k >= 0); }

		diameter_entry_t next() {
			j = parent.get_max_vertex(idx_below, k + 1, j);

			index_t face_index = idx_above - binomial_coeff(j, k + 1) + idx_below;

			diameter_t face_diameter = parent.compute_diameter(face_index, dim - 1);

			coefficient_t face_coefficient =
			    (k & 1 ? -1 + modulus : 1) * get_coefficient(simplex) % modulus;

			idx_below -= binomial_coeff(j, k + 1);
			idx_above += binomial_coeff(j, k);

			--k;

			return diameter_entry_t(face_diameter, face_index, face_coefficient);
		}
	};

#ifdef SCAN_APPARENT_PAIRS
	index_t get_simplex_index(const std::vector<index_t>& vertices) const {
		index_t index = 0;
		for (index_t i = 0; i < index_t(vertices.size()); ++i)
			index += binomial_coeff(vertices[i], i + 1);
		return index;
	}

	// The position, in the increasing list of vertices of a simplex, of the largest vertex whose
	// removal keeps the diameter, or -1 if there is none.
	index_t get_max_removable_position(const std::vector<index_t>& vertices,
	                                   const diameter_t diameter) const {
#ifdef EDGE_LEXICOGRAPHIC
		// The removable vertices are those outside the maximal edge.
		if (vertices.size() < 3) return -1;
		const std::pair<uint32_t, uint32_t>& edge = order.edges[diameter];
		index_t i = vertices.size() - 1;
		while (vertices[i] == edge.first || vertices[i] == edge.second) --i;
		return i;
#else
		// A vertex is removable if and only if some diametral edge avoids it.
		assert(vertices.size() <= 64);
		uint64_t common = ~uint64_t(0);
		for (index_t i = 1; i < index_t(vertices.size()); ++i)
			for (index_t j = 0; j < i; ++j)
				if (dist(vertices[i], vertices[j]) == diameter)
					common &= (uint64_t(1) << i) | (uint64_t(1) << j);
		for (index_t i = vertices.size(); i-- > 0;)
			if (!(common >> i & 1)) return i;
		return -1;
#endif
	}

	// The largest vertex above the bound and outside the simplex that extends the simplex without
	// increasing its diameter, or -1 if there is none.
	index_t get_max_extension(const std::vector<index_t>& vertices, const diameter_t diameter,
	                          const index_t bound) const;

	diameter_entry_t get_cofacet(const diameter_entry_t simplex, const std::vector<index_t>& vertices,
	                             const index_t u) const {
		index_t index = 0, k = 0;
		for (index_t i = 0; i < index_t(vertices.size()); ++i)
			if (vertices[i] < u) {
				index += binomial_coeff(vertices[i], i + 1);
				++k;
			} else
				index += binomial_coeff(vertices[i], i + 2);
		index += binomial_coeff(u, k + 1);
		return diameter_entry_t(get_diameter(simplex), index,
		                        (k & 1 ? modulus - 1 : 1) * get_coefficient(simplex) % modulus);
	}

	// The maximal facet of a simplex deletes its largest removable vertex x. The pair is apparent
	// if and only if no vertex above x extends the facet without increasing its diameter.
	diameter_entry_t get_zero_apparent_facet(const diameter_entry_t simplex,
	                                         const std::vector<index_t>& vertices) {
		const diameter_t diameter = get_diameter(simplex);
		const index_t x = get_max_removable_position(vertices, diameter);
		if (x == -1) return diameter_entry_t(-1);
		facet_vertices.assign(vertices.begin(), vertices.end());
		facet_vertices.erase(facet_vertices.begin() + x);
		if (get_max_extension(facet_vertices, diameter, vertices[x]) != -1)
			return diameter_entry_t(-1);
		return diameter_entry_t(diameter, get_simplex_index(facet_vertices),
		                        (x & 1 ? modulus - 1 : 1) * get_coefficient(simplex) % modulus);
	}

	// The minimal cofacet of a simplex with the same diameter adds the largest vertex u that
	// extends the simplex without increasing its diameter. The pair is apparent only if u exceeds
	// all removable vertices of the simplex; in the edge-lexicographic order, this suffices.
	diameter_entry_t get_zero_apparent_cofacet(const diameter_entry_t simplex,
	                                           const std::vector<index_t>& vertices) {
		const diameter_t diameter = get_diameter(simplex);
		const index_t y = get_max_removable_position(vertices, diameter);
		const index_t u = get_max_extension(vertices, diameter, y == -1 ? -1 : vertices[y]);
		if (u == -1) return diameter_entry_t(-1);
#ifndef EDGE_LEXICOGRAPHIC
		// With equal lengths, a vertex above u may be removable from the cofacet as well.
		facet_vertices.assign(vertices.begin(), vertices.end());
		facet_vertices.insert(std::upper_bound(facet_vertices.begin(), facet_vertices.end(), u), u);
		if (facet_vertices[get_max_removable_position(facet_vertices, diameter)] != u)
			return diameter_entry_t(-1);
#endif
		return get_cofacet(simplex, vertices, u);
	}

	bool is_in_zero_apparent_pair(const diameter_entry_t simplex,
	                              const std::vector<index_t>& vertices) {
		return (get_index(get_zero_apparent_cofacet(simplex, vertices)) != -1) ||
		       (get_index(get_zero_apparent_facet(simplex, vertices)) != -1);
	}

	diameter_entry_t get_zero_apparent_facet(const diameter_entry_t simplex, const index_t dim) {
		simplex_vertices.resize(dim + 1);
		get_simplex_vertices(get_index(simplex), dim, n, simplex_vertices.rbegin());
		return get_zero_apparent_facet(simplex, simplex_vertices);
	}

	diameter_entry_t get_zero_apparent_cofacet(const diameter_entry_t simplex, const index_t dim) {
		simplex_vertices.resize(dim + 1);
		get_simplex_vertices(get_index(simplex), dim, n, simplex_vertices.rbegin());
		return get_zero_apparent_cofacet(simplex, simplex_vertices);
	}

	bool is_in_zero_apparent_pair(const diameter_entry_t simplex, const index_t dim) {
		simplex_vertices.resize(dim + 1);
		get_simplex_vertices(get_index(simplex), dim, n, simplex_vertices.rbegin());
		return is_in_zero_apparent_pair(simplex, simplex_vertices);
	}
#else
	diameter_entry_t get_zero_pivot_facet(const diameter_entry_t simplex, const index_t dim) {
		static simplex_boundary_enumerator facets(0, *this);
		facets.set_simplex(simplex, dim);
		while (facets.has_next()) {
			diameter_entry_t facet = facets.next();
			if (get_diameter(facet) == get_diameter(simplex)) return facet;
		}
		return diameter_entry_t(-1);
	}

	diameter_entry_t get_zero_pivot_cofacet(const diameter_entry_t simplex, const index_t dim) {
		static simplex_coboundary_enumerator cofacets(*this);
		cofacets.set_simplex(simplex, dim);
		while (cofacets.has_next()) {
			diameter_entry_t cofacet = cofacets.next();
			if (get_diameter(cofacet) == get_diameter(simplex)) return cofacet;
		}
		return diameter_entry_t(-1);
	}

	diameter_entry_t get_zero_apparent_facet(const diameter_entry_t simplex, const index_t dim) {
		diameter_entry_t facet = get_zero_pivot_facet(simplex, dim);
		return ((get_index(facet) != -1) &&
		        (get_index(get_zero_pivot_cofacet(facet, dim - 1)) == get_index(simplex)))
		           ? facet
		           : diameter_entry_t(-1);
	}

	diameter_entry_t get_zero_apparent_cofacet(const diameter_entry_t simplex, const index_t dim) {
		diameter_entry_t cofacet = get_zero_pivot_cofacet(simplex, dim);
		return ((get_index(cofacet) != -1) &&
		        (get_index(get_zero_pivot_facet(cofacet, dim + 1)) == get_index(simplex)))
		           ? cofacet
		           : diameter_entry_t(-1);
	}

	bool is_in_zero_apparent_pair(const diameter_entry_t simplex, const index_t dim) {
		return (get_index(get_zero_apparent_cofacet(simplex, dim)) != -1) ||
		       (get_index(get_zero_apparent_facet(simplex, dim)) != -1);
	}

#endif

#ifdef ENUMERATE_COLUMNS_IN_ORDER
	// The vertices below the bound and outside the simplex that extend the simplex without
	// increasing its diameter, in increasing order.
	void get_extensions_below(const std::vector<index_t>& vertices, const diameter_t diameter,
	                          const index_t bound, std::vector<index_t>& extensions) const;

	// Given the simplices of dimension dim - 1 in reverse filtration order, list those of dimension
	// dim in reverse filtration order. Every simplex of dimension dim is obtained exactly once, from
	// the facet that deletes its smallest vertex outside the maximal edge, by adding a vertex u below
	// the other vertices outside the maximal edge with all edges to the facet earlier than its
	// maximal edge. Listing these cofacets of each facet in increasing order of u lists each step
	// in reverse filtration order, and the steps are listed in reverse filtration order as well.
	void assemble_columns_to_reduce(std::vector<diameter_index_t>& simplices,
	                                std::vector<diameter_index_t>& columns_to_reduce,
	                                entry_hash_map& pivot_column_index, index_t dim) {

#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << "assembling columns" << std::flush;
		std::chrono::steady_clock::time_point next = std::chrono::steady_clock::now() + time_step;
#endif

		columns_to_reduce.clear();
		std::vector<diameter_index_t> next_simplices;
		std::vector<index_t> facet(dim), cofacet(dim + 1), extensions;

		for (const diameter_index_t& simplex : simplices) {
#ifdef INDICATE_PROGRESS
			if (std::chrono::steady_clock::now() > next) {
				std::cerr << clear_line << "assembling " << next_simplices.size()
				          << " columns (processing " << std::distance(&simplices[0], &simplex)
				          << "/" << simplices.size() << " simplices)" << std::flush;
				next = std::chrono::steady_clock::now() + time_step;
			}
#endif
			const diameter_t diameter = get_diameter(simplex);
			const std::pair<uint32_t, uint32_t>& edge = order.edges[diameter];
			get_simplex_vertices(get_index(simplex), dim - 1, n, facet.rbegin());
			index_t bound = n;
			for (index_t v : facet)
				if (v != edge.first && v != edge.second) {
					bound = v;
					break;
				}
			get_extensions_below(facet, diameter, bound, extensions);
			for (index_t u : extensions) {
				index_t i = 0, index = 0;
				for (; i < dim && facet[i] < u; ++i) cofacet[i] = facet[i];
				cofacet[i] = u;
				for (; i < dim; ++i) cofacet[i + 1] = facet[i];
				for (index_t l = 0; l <= dim; ++l) index += binomial_coeff(cofacet[l], l + 1);
				diameter_entry_t entry(diameter, index, 1);
				if (dim < dim_max) next_simplices.push_back({diameter, index});
				COUNT_WORK_IN(dim, simplices, 1);
#ifdef SCAN_APPARENT_PAIRS
				if (is_in_zero_apparent_pair(entry, cofacet))
#else
				if (is_in_zero_apparent_pair(entry, dim))
#endif
					COUNT_WORK_IN(dim, apparent, 1);
				else if (pivot_column_index.find(get_entry(entry)) != pivot_column_index.end())
					COUNT_WORK_IN(dim, cleared, 1);
				else
					columns_to_reduce.push_back({diameter, index});
			}
		}

		if (dim < dim_max) simplices.swap(next_simplices);

#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << std::flush;
#endif
	}
#elif defined(CRITICAL_COLUMNS)
	// The children of a simplex with the given vertices (in increasing order) and maximal edge at
	// position p: the vertices of its lune above all its residual vertices, in decreasing order.
	// They are found among the neighbors by earlier edges of the vertex with the fewest of them, or,
	// for a dense matrix, among the vertices above the residual vertices if there are fewer of those.
	void get_children(const std::vector<index_t>& vertices, const diameter_t p,
	                  const index_t max_residual, std::vector<index_t>& children) const {
		children.clear();
		const index_t k = vertices.size();
		index_t shortest = 0;
		size_t end = 0, length = std::numeric_limits<size_t>::max();
		for (index_t i = 0; i < k; ++i) {
			const size_t bound = ranked_bound(vertices[i], p - 1);
			if (bound - ranked_offset[vertices[i]] < length) {
				length = bound - ranked_offset[vertices[i]];
				end = bound;
				shortest = i;
			}
		}
		if (std::is_same<DistanceMatrix, compressed_lower_diameter_matrix>::value &&
		    size_t(n - 1 - max_residual) < length) {
			for (index_t u = n - 1; u > max_residual; --u) {
				bool joined = true;
				for (index_t i = 0; i < k && joined; ++i)
					joined = vertices[i] != u && rank(u, vertices[i]) < p;
				if (joined) children.push_back(u);
			}
			return;
		}
		for (size_t j = end - length; j < end; ++j) {
			const index_t u = ranked_neighbors[j] & 0xffffffff;
			if (u <= max_residual) continue;
			bool joined = true;
			for (index_t i = 0; i < k && joined; ++i)
				joined = (i == shortest) || (vertices[i] != u && rank(u, vertices[i]) < p);
			if (joined) children.push_back(u);
		}
		std::sort(children.begin(), children.end(), std::greater<index_t>());
	}

	// For at most 2^14 vertices, the columns of all dimensions from 2 on are found in one
	// depth-first pass over the forest of maximal facets, with bitsets of the neighbors of each
	// vertex by earlier edges. The edges are taken in the edge order, and the edges before each are
	// added to the bitsets. A simplex keeps the bitset of its lune; the lune of its child adding u is
	// that bitset intersected with the bitset of u, and its children add the vertices of the lune
	// above all its residual vertices. The largest child, adding u0, is the minimal child, the
	// children joined to u0 have u0 as a child, and in the top dimension only the other children
	// are tested, each by one intersection with the children above it. The columns found are kept
	// until their dimension is reduced, when the cleared ones are dropped.
	std::vector<uint64_t> adjacency;
	std::vector<std::vector<diameter_index_t>> critical_simplices;
	size_t words;

	void enumerate_critical_simplices() {
		words = (n + 63) / 64;
		adjacency.assign(n * words, 0);
		critical_simplices.assign(dim_max + 1, {});
		std::vector<uint64_t> lunes(words * (dim_max + 1));
		std::vector<index_t> vertices;
		vertices.reserve(dim_max + 1);
		for (diameter_t p = 1; p <= order.threshold; ++p) {
			const index_t a = order.edges[p].first, b = order.edges[p].second;
			uint64_t* lune = &lunes[words];
			const uint64_t *row_a = &adjacency[a * words], *row_b = &adjacency[b * words];
			size_t lo = words, hi = 0;
			for (size_t w = 0; w < words; ++w)
				if ((lune[w] = row_a[w] & row_b[w])) {
					lo = std::min(lo, w);
					hi = w + 1;
				}
			if (lo < hi) {
				vertices.assign({a, b});
				visit_children(p, 1, -1, lunes, vertices, lo, hi);
			}
			adjacency[a * words + (b >> 6)] |= uint64_t(1) << (b & 63);
			adjacency[b * words + (a >> 6)] |= uint64_t(1) << (a & 63);
		}
	}

	// the children of the simplex of dimension dim with the given vertices, maximal edge at
	// position p, largest residual vertex max_residual and lune lunes[dim], which is zero outside
	// the words from lo to hi
	void visit_children(const diameter_t p, const index_t dim, const index_t max_residual,
	                    std::vector<uint64_t>& lunes, std::vector<index_t>& vertices,
	                    const size_t lo, const size_t hi) {
		const uint64_t* lune = &lunes[dim * words];
		// the children: the lune above max_residual
		const size_t mask_word = size_t(max_residual + 1) >> 6, first = std::max(lo, mask_word);
		const uint64_t mask = ~uint64_t(0) << ((max_residual + 1) & 63);
		auto children = [&](const size_t w) { return w == mask_word ? lune[w] & mask : lune[w]; };
		index_t u0 = -1;
		for (size_t w = hi; w-- > first;)
			if (const uint64_t x = children(w)) {
				u0 = 64 * w + 63 - __builtin_clzll(x);
				break;
			}
		if (u0 == -1) return;
		const index_t child_dim = dim + 1;
		const uint64_t* row0 = &adjacency[u0 * words];
		for (size_t w = first; w < hi; ++w) {
			uint64_t x = children(w);
			if (w == size_t(u0 >> 6)) x &= ~(uint64_t(1) << (u0 & 63));
			COUNT_WORK_IN(child_dim, simplices, __builtin_popcountll(x));
			if (child_dim == dim_max) {
				// the children joined to u0 have a child
				COUNT_WORK_IN(child_dim, apparent, __builtin_popcountll(x & row0[w]));
				x &= ~row0[w];
			}
			for (; x; x &= x - 1) {
				const index_t u = 64 * w + __builtin_ctzll(x);
				const uint64_t* row = &adjacency[u * words];
				uint64_t* child_lune = &lunes[child_dim * words];
				bool has_child = false;
				size_t child_lo = hi, child_hi = lo;
				if (child_dim < dim_max) {
					for (size_t v = lo; v < hi; ++v)
						if ((child_lune[v] = lune[v] & row[v])) {
							child_lo = std::min(child_lo, v);
							child_hi = v + 1;
						}
					for (size_t v = u >> 6; v < child_hi && !has_child; ++v)
						has_child = (child_lune[v] & (v == size_t(u >> 6)
						                                  ? ~uint64_t(0) << (u & 63) << 1
						                                  : ~uint64_t(0))) != 0;
				} else
					for (size_t v = u >> 6; v < hi && !has_child; ++v)
						has_child = (lune[v] & row[v] &
						             (v == size_t(u >> 6) ? ~uint64_t(0) << (u & 63) << 1
						                                  : ~uint64_t(0))) != 0;
				vertices.push_back(u);
				if (has_child) {
					COUNT_WORK_IN(child_dim, apparent, 1);
					visit_children(p, child_dim, u, lunes, vertices, child_lo, child_hi);
				} else
					critical_simplices[child_dim].push_back({p, simplex_index(vertices)});
				vertices.pop_back();
			}
		}
		// the minimal child
		COUNT_WORK_IN(child_dim, simplices, 1);
		COUNT_WORK_IN(child_dim, apparent, 1);
	}

	index_t simplex_index(std::vector<index_t> vertices) const {
		std::sort(vertices.begin(), vertices.end());
		index_t index = 0;
		for (size_t l = 0; l < vertices.size(); ++l) index += binomial_coeff(vertices[l], l + 1);
		return index;
	}

	// Given the simplices of dimension dim - 1 that have a child (or, for dim = 2, all edges), list
	// the columns of dimension dim: the children that are neither minimal children nor have a child
	// themselves, and that are not cleared, sorted in reverse filtration order. The children that
	// have a child are the simplices of dimension dim passed on to the next dimension.
	void assemble_columns_to_reduce(std::vector<diameter_index_t>& simplices,
	                                std::vector<diameter_index_t>& columns_to_reduce,
	                                entry_hash_map& pivot_column_index, index_t dim) {
		columns_to_reduce.clear();
		std::vector<diameter_index_t> next_simplices;
		std::vector<index_t> facet(dim), cofacet(dim + 1), children;

		if (n <= (1 << 14)) {
			if (critical_simplices.empty()) enumerate_critical_simplices();
			for (const diameter_index_t& simplex : critical_simplices[dim])
				if (pivot_column_index.find(get_entry(diameter_entry_t(
				        get_diameter(simplex), get_index(simplex), 1))) != pivot_column_index.end())
					COUNT_WORK_IN(dim, cleared, 1);
				else
					columns_to_reduce.push_back(simplex);
			std::vector<diameter_index_t>().swap(critical_simplices[dim]);
		} else
		for (const diameter_index_t& simplex : simplices) {
			const diameter_t p = get_diameter(simplex);
			const std::pair<uint32_t, uint32_t>& edge = order.edges[p];
			get_simplex_vertices(get_index(simplex), dim - 1, n, facet.rbegin());
			index_t max_residual = -1;
			for (index_t i = dim; i-- > 0;)
				if (facet[i] != edge.first && facet[i] != edge.second) {
					max_residual = facet[i];
					break;
				}
			if (get_lune_max(p) <= max_residual) continue;
			get_children(facet, p, max_residual, children);
			COUNT_WORK_IN(dim, simplices, children.size());
			for (size_t c = 0; c < children.size(); ++c) {
				const index_t u = children[c];
				bool has_child = false;
				for (size_t d = 0; d < c && !has_child; ++d) has_child = rank(u, children[d]) < p;
				if (c == 0 || (has_child && dim == dim_max)) {
					COUNT_WORK_IN(dim, apparent, 1);
					continue;
				}
				index_t i = 0, index = 0;
				for (; i < dim && facet[i] < u; ++i) cofacet[i] = facet[i];
				cofacet[i] = u;
				for (; i < dim; ++i) cofacet[i + 1] = facet[i];
				for (index_t l = 0; l <= dim; ++l) index += binomial_coeff(cofacet[l], l + 1);
				if (has_child) {
					COUNT_WORK_IN(dim, apparent, 1);
					next_simplices.push_back({p, index});
				} else if (pivot_column_index.find(get_entry(diameter_entry_t(p, index, 1))) !=
				           pivot_column_index.end())
					COUNT_WORK_IN(dim, cleared, 1);
				else
					columns_to_reduce.push_back({p, index});
			}
		}

		if (dim < dim_max) simplices.swap(next_simplices);
		std::sort(columns_to_reduce.begin(), columns_to_reduce.end(),
		          greater_diameter_or_smaller_index<diameter_index_t>);
		COUNT_WORK_IN(dim, sorted, columns_to_reduce.size());
	}
#else
	void assemble_columns_to_reduce(std::vector<diameter_index_t>& simplices,
	                                std::vector<diameter_index_t>& columns_to_reduce,
	                                entry_hash_map& pivot_column_index, index_t dim) {

#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << "assembling columns" << std::flush;
		std::chrono::steady_clock::time_point next = std::chrono::steady_clock::now() + time_step;
#endif

		columns_to_reduce.clear();
		std::vector<diameter_index_t> next_simplices;

		simplex_coboundary_enumerator cofacets(*this);

		for (diameter_index_t& simplex : simplices) {
			cofacets.set_simplex(diameter_entry_t(simplex, 1), dim - 1);

			while (cofacets.has_next(false)) {
#ifdef INDICATE_PROGRESS
				if (std::chrono::steady_clock::now() > next) {
					std::cerr << clear_line << "assembling " << next_simplices.size()
					          << " columns (processing " << std::distance(&simplices[0], &simplex)
					          << "/" << simplices.size() << " simplices)" << std::flush;
					next = std::chrono::steady_clock::now() + time_step;
				}
#endif
				auto cofacet = cofacets.next();
				if (get_diameter(cofacet) <= threshold) {
					if (dim < dim_max) next_simplices.push_back({get_diameter(cofacet), get_index(cofacet)});
					COUNT_WORK_IN(dim, simplices, 1);
					if (is_in_zero_apparent_pair(cofacet, dim))
						COUNT_WORK_IN(dim, apparent, 1);
					else if (pivot_column_index.find(get_entry(cofacet)) != pivot_column_index.end())
						COUNT_WORK_IN(dim, cleared, 1);
					else
						columns_to_reduce.push_back({get_diameter(cofacet), get_index(cofacet)});
				}
			}
		}

		if (dim < dim_max) simplices.swap(next_simplices);

#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << "sorting " << columns_to_reduce.size() << " columns"
		          << std::flush;
#endif

		std::sort(columns_to_reduce.begin(), columns_to_reduce.end(),
		          greater_diameter_or_smaller_index<diameter_index_t>);
		COUNT_WORK_IN(dim, sorted, columns_to_reduce.size());
#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << std::flush;
#endif
	}

#endif

	void compute_dim_0_pairs(std::vector<diameter_index_t>& edges,
	                         std::vector<diameter_index_t>& columns_to_reduce) {
#ifdef PRINT_PERSISTENCE_PAIRS
		std::cout << "persistence intervals in dim 0:" << std::endl;
#endif

		union_find dset(n);

		edges = get_edges();
#ifndef EDGE_LEXICOGRAPHIC
		std::sort(edges.rbegin(), edges.rend(),
		          greater_diameter_or_smaller_index<diameter_index_t>);
		COUNT_WORK_IN(1, sorted, edges.size());
#endif
		COUNT_WORK_IN(1, simplices, edges.size());
		std::vector<index_t> vertices_of_edge(2);
		for (auto e : edges) {
#ifdef EDGE_LEXICOGRAPHIC
			vertices_of_edge[0] = order.edges[get_diameter(e)].second;
			vertices_of_edge[1] = order.edges[get_diameter(e)].first;
#else
			get_simplex_vertices(get_index(e), 1, n, vertices_of_edge.rbegin());
#endif
			index_t u = dset.find(vertices_of_edge[0]), v = dset.find(vertices_of_edge[1]);

			if (u != v) {
#ifdef PRINT_PERSISTENCE_PAIRS
				if (get_length(get_diameter(e)) != 0)
					std::cout << " [0," << get_length(get_diameter(e)) << ")" << std::endl;
#endif
				dset.link(u, v);
			} else if (dim_max > 0) {
#ifdef CRITICAL_COLUMNS
				if (get_lune_max(get_diameter(e)) == -1)
#else
				if (get_index(get_zero_apparent_cofacet(e, 1)) == -1)
#endif
					columns_to_reduce.push_back(e);
				else
					COUNT_WORK_IN(1, apparent, 1);
			}
		}
		if (dim_max > 0) std::reverse(columns_to_reduce.begin(), columns_to_reduce.end());
#ifdef ENUMERATE_COLUMNS_IN_ORDER
		std::reverse(edges.begin(), edges.end());
#endif

#ifdef PRINT_PERSISTENCE_PAIRS
		for (index_t i = 0; i < n; ++i)
			if (dset.find(i) == i) std::cout << " [0, )" << std::endl;
#endif
	}

#ifdef RANKED_NEIGHBORS
	void init_ranked_neighbors() {
		ranked_offset.assign(n + 1, 0);
		for (diameter_t p = 1; p <= order.threshold; ++p) {
			++ranked_offset[order.edges[p].first + 1];
			++ranked_offset[order.edges[p].second + 1];
		}
		for (index_t v = 0; v < n; ++v) ranked_offset[v + 1] += ranked_offset[v];
		ranked_neighbors.resize(ranked_offset[n]);
		std::vector<size_t> next(ranked_offset.begin(), ranked_offset.end() - 1);
		for (diameter_t p = 1; p <= order.threshold; ++p) {
			const uint64_t u = order.edges[p].first, v = order.edges[p].second;
			ranked_neighbors[next[u]++] = uint64_t(p) << 32 | v;
			ranked_neighbors[next[v]++] = uint64_t(p) << 32 | u;
		}
		if (n <= (1 << 12)) {
			rank_matrix.assign(n * n, max_value<diameter_t>());
			for (diameter_t p = 1; p <= order.threshold; ++p) {
				const index_t u = order.edges[p].first, v = order.edges[p].second;
				rank_matrix[u * n + v] = rank_matrix[v * n + u] = p;
			}
		}
#ifdef LUNE_MAX
		lune_max.assign(order.threshold + 1, -2);
		// With at most 2^14 vertices, compute the largest vertices of all lunes in advance, adding
		// the edges in order to bitsets of the neighbors and intersecting those of both vertices.
		if (n <= (1 << 14)) {
			const size_t words = (n + 63) / 64;
			std::vector<uint64_t> adjacent(n * words, 0);
			for (diameter_t p = 1; p <= order.threshold; ++p) {
				const index_t a = order.edges[p].first, b = order.edges[p].second;
				const uint64_t *row_a = &adjacent[a * words], *row_b = &adjacent[b * words];
				index_t result = -1;
				for (size_t w = words; w-- > 0;)
					if (uint64_t common = row_a[w] & row_b[w]) {
						result = 64 * w + 63 - __builtin_clzll(common);
						break;
					}
				lune_max[p] = result;
				adjacent[a * words + b / 64] |= uint64_t(1) << (b % 64);
				adjacent[b * words + a / 64] |= uint64_t(1) << (a % 64);
			}
		}
#endif
	}

	// the position of the edge {u, v}
	diameter_t rank(const index_t u, const index_t v) const {
		return rank_matrix.empty() ? dist(u, v) : rank_matrix[u * n + v];
	}

	// the first entry in the ranked neighbors of v whose position exceeds p
	size_t ranked_bound(const index_t v, const diameter_t p) const {
		return std::lower_bound(ranked_neighbors.begin() + ranked_offset[v],
		                        ranked_neighbors.begin() + ranked_offset[v + 1],
		                        uint64_t(p + 1) << 32) -
		       ranked_neighbors.begin();
	}

#ifdef LUNE_MAX
	// the largest vertex of the lune of the edge at position p, or -1 if the lune is empty
	index_t get_lune_max(const diameter_t p) const {
		if (lune_max[p] != -2) return lune_max[p];
		index_t a = order.edges[p].first, b = order.edges[p].second;
		size_t begin_a = ranked_offset[a], end_a = ranked_bound(a, p - 1);
		size_t begin_b = ranked_offset[b], end_b = ranked_bound(b, p - 1);
		if (end_b - begin_b < end_a - begin_a) {
			std::swap(a, b);
			std::swap(begin_a, begin_b);
			std::swap(end_a, end_b);
		}
		// For a dense matrix, scan the vertices downwards, but not for longer than the walk of the
		// earlier neighbors of a.
		if (std::is_same<DistanceMatrix, compressed_lower_diameter_matrix>::value) {
			index_t u = n - 1;
			for (size_t steps = end_a - begin_a; steps-- > 0 && u >= 0; --u)
				if (u != a && u != b && rank(u, a) < p && rank(u, b) < p) return lune_max[p] = u;
			if (u < 0) return lune_max[p] = -1;
		}
		index_t result = -1;
		for (size_t i = begin_a; i < end_a; ++i) {
			const index_t u = ranked_neighbors[i] & 0xffffffff;
			if (u > result && rank(u, b) < p) result = u;
		}
		return lune_max[p] = result;
	}

	// whether some vertex u with lo < u <= hi outside the k vertices is joined to all of them by
	// edges preceding the edge at position p: a scan of the range of vertices for a dense matrix,
	// or of the neighbors by earlier edges of the vertex with the fewest of them, whichever is
	// shorter
	mutable std::vector<const diameter_t*> rows;
	bool has_extension_between(const index_t* vertices, const index_t k, const diameter_t p,
	                           const index_t lo, const index_t hi) const {
		if (!rank_matrix.empty()) {
			// scan the rows of the k vertices, in which the vertices themselves have the maximal value
			rows.resize(k);
			for (index_t i = 0; i < k; ++i) rows[i] = &rank_matrix[vertices[i] * n];
			// blocks of 16 vertices, each tested without branches, so that the compiler can use
			// vector instructions
			index_t u = lo + 1;
			for (; u + 16 <= hi + 1; u += 16) {
				uint32_t joined = 0;
				if (k == 3) {
					const diameter_t *r0 = rows[0] + u, *r1 = rows[1] + u, *r2 = rows[2] + u;
					for (int j = 0; j < 16; ++j) joined |= (r0[j] < p) & (r1[j] < p) & (r2[j] < p);
				} else {
					uint8_t all[16];
					for (int j = 0; j < 16; ++j) all[j] = 1;
					for (index_t i = 0; i < k; ++i)
						for (int j = 0; j < 16; ++j) all[j] &= rows[i][u + j] < p;
					for (int j = 0; j < 16; ++j) joined |= all[j];
				}
				if (joined) return true;
			}
			for (; u <= hi; ++u) {
				bool joined = true;
				for (index_t i = 0; i < k && joined; ++i) joined = rows[i][u] < p;
				if (joined) return true;
			}
			return false;
		}
		index_t shortest = 0;
		size_t end = 0, length = std::numeric_limits<size_t>::max();
		for (index_t i = 0; i < k; ++i) {
			const size_t bound = ranked_bound(vertices[i], p - 1);
			if (bound - ranked_offset[vertices[i]] < length) {
				length = bound - ranked_offset[vertices[i]];
				end = bound;
				shortest = i;
			}
		}
		if (std::is_same<DistanceMatrix, compressed_lower_diameter_matrix>::value &&
		    size_t(hi - lo) < length) {
			for (index_t u = hi; u > lo; --u) {
				bool joined = true;
				for (index_t i = 0; i < k && joined; ++i)
					joined = vertices[i] != u && rank(u, vertices[i]) < p;
				if (joined) return true;
			}
			return false;
		}
		for (size_t j = end - length; j < end; ++j) {
			const index_t u = ranked_neighbors[j] & 0xffffffff;
			if (u <= lo || u > hi) continue;
			bool joined = true;
			for (index_t i = 0; i < k && joined; ++i)
				joined = (i == shortest) || (vertices[i] != u && rank(u, vertices[i]) < p);
			if (joined) return true;
		}
		return false;
	}

#endif
#endif

#ifdef STREAM_COBOUNDARIES
	diameter_entry_t make_cofacet(const diameter_entry_t simplex, const index_t* vertices,
	                              const index_t k, const index_t u, const diameter_t diameter) const {
		index_t index = 0, below = 0;
		for (index_t i = 0; i < k; ++i)
			if (vertices[i] < u) {
				index += binomial_coeff(vertices[i], i + 1);
				++below;
			} else
				index += binomial_coeff(vertices[i], i + 2);
		index += binomial_coeff(u, below + 1);
		return diameter_entry_t(diameter, index,
		                        (below & 1 ? modulus - 1 : 1) * get_coefficient(simplex) % modulus);
	}

#ifdef SKIP_SIMPLICES_WITH_CHILD
	// whether the simplex with the k vertices, the first two of which span its maximal edge at
	// position p, has a child: whether a vertex of the lune of the simplex exceeds all its residual
	// vertices
	bool has_child(const index_t* vertices, const index_t k, const diameter_t p) const {
		const index_t max_residual = *std::max_element(vertices + 2, vertices + k);
		const index_t u = get_lune_max(p);
		if (u <= max_residual) return false;
		bool joined = true;
		for (index_t i = 2; i < k && joined; ++i) joined = rank(u, vertices[i]) < p;
		return joined || has_extension_between(vertices, k, p, max_residual, u - 1);
	}

#endif

	// A working coboundary that merges lazy streams of cofacets in filtration order.
	class coboundary_streams {
		struct stream_t {
			diameter_entry_t simplex;
			index_t k;              // the number of vertices
			size_t vertices;        // offset of the vertices, in increasing order
			size_t lune, lune_next, lune_end; // the lune, in decreasing order
			size_t positions;       // per vertex, the next position in its ranked neighbors
			index_t max_residual;   // the largest vertex outside the maximal edge, or -1
			bool outside;           // whether the cofacets outside the step have been started
#ifdef FOREST_STREAMS
			bool lune_ready;        // whether the lune has been computed
#ifdef FOREST_ENGINEERING
			uint16_t batch;         // the entries walked at least before a bound is left
#endif
			bool has_floor;         // whether only the cofacets after the floor are generated
			diameter_entry_t floor;
#endif
		};
		// A head that is a bound is not part of the coboundary (a cofacet with a child, or with
		// FOREST_STREAMS the position reached by an unfinished walk), but the next cofacet of its
		// stream comes after it. Bounds come first among heads with the same maximal edge.
		struct head_t {
			diameter_entry_t entry;
			index_t stream;
			bool bound;
		};
		struct head_comp {
			bool operator()(const head_t& a, const head_t& b) const {
				if (get_diameter(a.entry) != get_diameter(b.entry))
					return get_diameter(a.entry) > get_diameter(b.entry);
				if (a.bound != b.bound) return b.bound;
				return get_index(a.entry) < get_index(b.entry);
			}
		};

#ifdef FOREST_ENGINEERING
		// A radix heap on the positions of the maximal edges, since within a column no head is
		// pushed below the last head taken. Bucket i > 0 holds the heads whose position differs
		// from the base `last` first in bit i - 1, and bucket 0 those at the base, as a binary heap.
		// Peeking can raise the base above the last head taken; heads pushed below the base go to
		// the binary heap `low`, which then holds the first head.
		struct radix_heap {
			std::vector<head_t> buckets[33], low;
			diameter_t last = 0;
			size_t count = 0;
			static int bucket(const diameter_t k, const diameter_t last) {
				return k == last ? 0 : 32 - __builtin_clz(uint32_t(k ^ last));
			}
			bool empty() const { return count == 0; }
			void push(const head_t& h) {
				const diameter_t k = get_diameter(h.entry);
				++count;
				if (k < last) {
					low.push_back(h);
					std::push_heap(low.begin(), low.end(), head_comp());
					return;
				}
				const int i = bucket(k, last);
				buckets[i].push_back(h);
				if (!i) std::push_heap(buckets[0].begin(), buckets[0].end(), head_comp());
			}
			const head_t& top() {
				if (!low.empty()) return low.front();
				if (buckets[0].empty()) {
					int i = 1;
					while (buckets[i].empty()) ++i;
					diameter_t m = get_diameter(buckets[i][0].entry);
					for (const head_t& h : buckets[i]) m = std::min(m, get_diameter(h.entry));
					last = m;
					for (const head_t& h : buckets[i]) buckets[bucket(get_diameter(h.entry), last)].push_back(h);
					buckets[i].clear();
					std::make_heap(buckets[0].begin(), buckets[0].end(), head_comp());
				}
				return buckets[0].front();
			}
			void pop() {
				--count;
				if (!low.empty()) {
					std::pop_heap(low.begin(), low.end(), head_comp());
					low.pop_back();
					return;
				}
				top();
				std::pop_heap(buckets[0].begin(), buckets[0].end(), head_comp());
				buckets[0].pop_back();
			}
			void clear() {
				for (auto& b : buckets) b.clear();
				low.clear();
				last = 0;
				count = 0;
			}
		};
#endif

		const ripser& parent;
		std::vector<stream_t> streams;
		std::vector<index_t> vertex_arena;
		std::vector<size_t> position_arena;
		std::vector<index_t> cofacet_vertices;
		std::vector<const diameter_t*> rows;
#ifdef FOREST_ENGINEERING
		radix_heap heap;
#else
		std::priority_queue<head_t, std::vector<head_t>, head_comp> heap;
#endif
#ifdef FOREST_STREAMS
		bool has_floor = false;
		diameter_entry_t floor;
#endif

	public:
		size_t heads = 0, bounds = 0;

		coboundary_streams(const ripser& _parent) : parent(_parent) {}

		void clear() {
			streams.clear();
			vertex_arena.clear();
			position_arena.clear();
#ifdef FOREST_ENGINEERING
			heap.clear();
#else
			heap = decltype(heap)();
#endif
#ifdef FOREST_STREAMS
			has_floor = false;
#endif
		}

#ifdef FOREST_STREAMS
		// Streams added from now on generate only the cofacets after the given pivot.
		void set_floor(const diameter_entry_t pivot) {
			has_floor = true;
			floor = pivot;
		}
#endif

#ifdef SKIP_SIMPLICES_WITH_CHILD
		// Advance the streams whose heads at the top are bounds.
		void settle() {
			while (!heap.empty() && heap.top().bound) pop();
		}
		bool empty() {
			settle();
			return heap.empty();
		}
		diameter_entry_t top() {
			settle();
			return heap.top().entry;
		}
#else
		bool empty() const { return heap.empty(); }
		diameter_entry_t top() const { return heap.top().entry; }
#endif
		void push(const diameter_entry_t e) { heap.push({e, -1, false}); }
		void push_head(const diameter_entry_t e, const index_t s, const bool bound = false) {
			heap.push({e, s, bound});
			if (!bound) ++heads;
#ifdef COUNT_WORK
			else ++bounds;
#endif
		}
		void pop() {
			const index_t s = heap.top().stream;
			heap.pop();
			diameter_entry_t e;
			bool bound;
			if (s != -1 && next(s, e, bound)) push_head(e, s, bound);
		}

		// Start the stream of the cofacets of the simplex; next yields its first cofacet.
		index_t add_stream(const diameter_entry_t simplex, const index_t dim) {
			const index_t k = dim + 1;
			const diameter_t p = get_diameter(simplex);
			stream_t st;
			st.simplex = simplex;
			st.k = k;
			st.vertices = vertex_arena.size();
			vertex_arena.resize(st.vertices + k);
			parent.get_simplex_vertices(get_index(simplex), dim, parent.n, vertex_arena.rbegin());
			cofacet_vertices.assign(vertex_arena.end() - k, vertex_arena.end());
			const index_t* v = cofacet_vertices.data();
			const index_t a = parent.order.edges[p].first, b = parent.order.edges[p].second;
			st.max_residual = -1;
			for (index_t i = k; i-- > 0;)
				if (v[i] != a && v[i] != b) {
					st.max_residual = v[i];
					break;
				}
#ifdef FOREST_STREAMS
			st.has_floor = has_floor;
			st.floor = floor;
			st.positions = position_arena.size();
			st.outside = false;
			st.lune = st.lune_next = st.lune_end = vertex_arena.size();
			if (has_floor && get_diameter(floor) > p) {
				// the floor is outside the step: start the lists at its position
				for (index_t i = 0; i < k; ++i)
					position_arena.push_back(parent.ranked_bound(v[i], get_diameter(floor) - 1));
				st.lune_ready = st.outside = true;
#ifdef FOREST_ENGINEERING
				st.batch = FIRST_BATCH;
#endif
			} else {
				for (index_t i = 0; i < k; ++i) position_arena.push_back(parent.ranked_bound(v[i], p));
				st.lune_ready = false;
#ifdef FOREST_ENGINEERING
				st.batch = FIRST_BATCH;
#endif
			}
			streams.push_back(st);
			return streams.size() - 1;
		}

		// the lune of the simplex of the stream, in decreasing order
		void compute_lune(stream_t& st) {
			st.lune_ready = true;
			const index_t k = st.k;
			const diameter_t p = get_diameter(st.simplex);
			cofacet_vertices.assign(vertex_arena.begin() + st.vertices,
			                        vertex_arena.begin() + st.vertices + k);
			const index_t* v = cofacet_vertices.data();
			index_t shortest = 0;
			size_t shortest_length = std::numeric_limits<size_t>::max(), shortest_end = 0;
			for (index_t i = 0; i < k; ++i) {
				const size_t bound = parent.ranked_bound(v[i], p);
				if (bound - parent.ranked_offset[v[i]] < shortest_length) {
					shortest_length = bound - parent.ranked_offset[v[i]];
					shortest_end = bound;
					shortest = i;
				}
			}
			st.lune = vertex_arena.size();
#ifdef FOREST_ENGINEERING
			if (!parent.rank_matrix.empty() && size_t(parent.n) < 4 * shortest_length) {
				// the rows of the vertices, in which the vertices themselves have the maximal value
				rows.resize(k);
				for (index_t i = 0; i < k; ++i) rows[i] = &parent.rank_matrix[v[i] * parent.n];
				for (index_t u = parent.n; u-- > 0;) {
					bool joined = true;
					for (index_t i = 0; i < k && joined; ++i) joined = rows[i][u] < p;
					if (joined) vertex_arena.push_back(u);
				}
				st.lune_end = vertex_arena.size();
				st.lune_next = st.lune;
				return;
			}
#endif
			for (size_t j = shortest_end - shortest_length; j < shortest_end; ++j) {
				const uint64_t entry = parent.ranked_neighbors[j];
				if ((entry >> 32) >= p) break;
				const index_t u = entry & 0xffffffff;
				bool joined = true;
				for (index_t i = 0; i < k && joined; ++i)
					joined = (i == shortest) || (v[i] != u && parent.rank(u, v[i]) < p);
				if (joined) vertex_arena.push_back(u);
			}
			st.lune_end = vertex_arena.size();
			std::sort(vertex_arena.begin() + st.lune, vertex_arena.end(), std::greater<index_t>());
			st.lune_next = st.lune;
		}
#else
			// the positions after p, and the vertex with the fewest earlier neighbors
			st.positions = position_arena.size();
			index_t shortest = 0;
			size_t shortest_length = std::numeric_limits<size_t>::max();
			for (index_t i = 0; i < k; ++i) {
				const size_t bound = parent.ranked_bound(v[i], p);
				position_arena.push_back(bound);
				if (bound - parent.ranked_offset[v[i]] < shortest_length) {
					shortest_length = bound - parent.ranked_offset[v[i]];
					shortest = i;
				}
			}
			// the lune: the neighbors of that vertex by earlier edges joined to all others by
			// earlier edges
			st.lune = vertex_arena.size();
			for (size_t j = parent.ranked_offset[v[shortest]],
			            end = position_arena[st.positions + shortest];
			     j < end; ++j) {
				const uint64_t entry = parent.ranked_neighbors[j];
				if ((entry >> 32) >= p) break;
				const index_t u = entry & 0xffffffff;
				bool joined = true;
				for (index_t i = 0; i < k && joined; ++i)
					joined = (i == shortest) || (v[i] != u && parent.rank(u, v[i]) < p);
				if (joined) vertex_arena.push_back(u);
			}
			st.lune_end = vertex_arena.size();
			std::sort(vertex_arena.begin() + st.lune, vertex_arena.end(), std::greater<index_t>());
			st.lune_next = st.lune;
			st.outside = false;
			streams.push_back(st);
			return streams.size() - 1;
		}
#endif

		// the next cofacet of the stream, if any; with SKIP_SIMPLICES_WITH_CHILD, a cofacet with a
		// child is returned as a bound
		bool next(const index_t s, diameter_entry_t& result, bool& bound) {
			bound = false;
#ifdef FOREST_STREAMS
			if (!streams[s].lune_ready) compute_lune(streams[s]);
#endif
			stream_t& st = streams[s];
			const index_t k = st.k;
			const index_t* v = &vertex_arena[st.vertices];
			const diameter_t p = get_diameter(st.simplex);
#ifdef FOREST_ENGINEERING
			// the entries walked before a bound may be left, doubled at each bound up to MAX_BATCH
			const size_t batch = st.batch;
			auto leave_bound = [&]() { st.batch = std::min(2 * st.batch, MAX_BATCH); };
#elif defined(FOREST_STREAMS)
			const size_t batch = 0;
			auto leave_bound = []() {};
#endif
			size_t walked = 0;
			while (st.lune_next < st.lune_end) {
				const index_t u = vertex_arena[st.lune_next++];
				++walked;
#ifdef SKIP_SIMPLICES_WITH_CHILD
				// The cofacet adding u has a child if and only if a larger vertex of the lune
				// above all residual vertices is joined to u by an earlier edge.
				bound = false;
				for (size_t j = st.lune; j + 1 < st.lune_next && !bound; ++j) {
					const index_t w = vertex_arena[j];
					if (w <= st.max_residual) break;
					bound = parent.rank(u, w) < p;
				}
#ifdef FOREST_STREAMS
				if (bound && (before_top(p) || walked < batch)) continue;
#else
				if (bound && before_top(p)) continue;
#endif
#endif
				result = parent.make_cofacet(st.simplex, v, k, u, p);
#ifdef FOREST_STREAMS
				if (st.has_floor && !after_floor(st, result)) continue;
				if (bound) leave_bound();
#endif
				return true;
			}
			size_t* position = &position_arena[st.positions];
#ifdef FOREST_STREAMS
			// Walk the lists together, by increasing position.
			for (size_t steps = walked;; ++steps) {
				index_t best = -1;
				uint64_t best_entry = std::numeric_limits<uint64_t>::max();
				for (index_t i = 0; i < k; ++i)
					if (position[i] < parent.ranked_offset[v[i] + 1] &&
					    parent.ranked_neighbors[position[i]] < best_entry) {
						best_entry = parent.ranked_neighbors[position[i]];
						best = i;
					}
				if (best == -1) return false;
				const diameter_t q = best_entry >> 32;
				if (steps >= std::max(batch, size_t(WALK_STEPS)) && !before_top(q)) {
					result = diameter_entry_t(q, 0, 0);
					bound = true;
					leave_bound();
					return true;
				}
				++position[best];
				const index_t w = best_entry & 0xffffffff;
				bool joined = true;
				for (index_t j = 0; j < k && joined; ++j)
					joined = (j == best) || parent.rank(w, v[j]) < q;
				if (!joined) continue;
				cofacet_vertices.resize(k + 1);
				cofacet_vertices[0] = v[best];
				cofacet_vertices[1] = w;
				for (index_t i = 0, j = 2; i < k; ++i)
					if (i != best) cofacet_vertices[j++] = v[i];
				bound = parent.has_child(cofacet_vertices.data(), k + 1, q);
				if (bound && (before_top(q) || steps < batch)) continue;
				result = parent.make_cofacet(st.simplex, v, k, w, q);
				if (st.has_floor && !after_floor(st, result)) {
					bound = false;
					continue;
				}
				if (bound) leave_bound();
				return true;
			}
#endif
			if (!st.outside) {
				st.outside = true;
				for (index_t i = 0; i < k; ++i) advance(v, k, i, position[i]);
			}
			while (true) {
				index_t best = -1;
				uint64_t best_entry = std::numeric_limits<uint64_t>::max();
				for (index_t i = 0; i < k; ++i)
					if (position[i] < parent.ranked_offset[v[i] + 1] &&
					    parent.ranked_neighbors[position[i]] < best_entry) {
						best_entry = parent.ranked_neighbors[position[i]];
						best = i;
					}
				if (best == -1) return false;
				++position[best];
				advance(v, k, best, position[best]);
				const diameter_t q = best_entry >> 32;
				const index_t w = best_entry & 0xffffffff;
#ifdef SKIP_SIMPLICES_WITH_CHILD
				cofacet_vertices.resize(k + 1);
				cofacet_vertices[0] = v[best];
				cofacet_vertices[1] = w;
				for (index_t i = 0, j = 2; i < k; ++i)
					if (i != best) cofacet_vertices[j++] = v[i];
				bound = parent.has_child(cofacet_vertices.data(), k + 1, q);
				if (bound && before_top(q)) continue;
#endif
				result = parent.make_cofacet(st.simplex, v, k, w, q);
				return true;
			}
		}

	private:
#ifdef FOREST_STREAMS
		// whether the cofacet comes after the floor of the stream in filtration order
		static bool after_floor(const stream_t& st, const diameter_entry_t e) {
			return get_diameter(e) > get_diameter(st.floor) ||
			       (get_diameter(e) == get_diameter(st.floor) &&
			        get_index(e) < get_index(st.floor));
		}
#endif
#ifdef SKIP_SIMPLICES_WITH_CHILD
		// whether a bound at the position q would come first in the heap, since bounds come first
		// among heads with the same maximal edge, and would thus be dropped at once: the stream then
		// goes on without pushing it
		bool before_top(const diameter_t q) {
			return !heap.empty() && q <= get_diameter(heap.top().entry);
		}
#endif

		// Advance the position in the ranked neighbors of the vertex v[i] to the next neighbor w
		// joined to all other vertices by earlier edges, so that {v[i], w} is the maximal edge of
		// the cofacet adding w.
		void advance(const index_t* v, const index_t k, const index_t i, size_t& position) const {
			for (const size_t end = parent.ranked_offset[v[i] + 1]; position < end; ++position) {
				const uint64_t entry = parent.ranked_neighbors[position];
				const diameter_t q = entry >> 32;
				const index_t w = entry & 0xffffffff;
				bool joined = true;
				for (index_t j = 0; j < k && joined; ++j)
					joined = (j == i) || parent.rank(w, v[j]) < q;
				if (joined) return;
			}
		}
	};
#endif

	template <typename Column> diameter_entry_t pop_pivot(Column& column) {
		diameter_entry_t pivot(-1);
#ifdef USE_COEFFICIENTS
		while (!column.empty()) {
			if (get_coefficient(pivot) == 0)
				pivot = column.top();
			else if (get_index(column.top()) != get_index(pivot))
				return pivot;
			else
				set_coefficient(pivot,
				                (get_coefficient(pivot) + get_coefficient(column.top())) % modulus);
			column.pop();
		}
		return (get_coefficient(pivot) == 0) ? -1 : pivot;
#else
		while (!column.empty()) {
			pivot = column.top();
			column.pop();
			if (column.empty() || get_index(column.top()) != get_index(pivot)) return pivot;
			column.pop();
		}
		return -1;
#endif
	}

#ifdef FOREST_STREAMS
	// The pivot is not pushed back: the coboundaries added next start after it.
	diameter_entry_t get_pivot(coboundary_streams& column) { return pop_pivot(column); }
#endif

	template <typename Column> diameter_entry_t get_pivot(Column& column) {
		diameter_entry_t result = pop_pivot(column);
		if (get_index(result) != -1) column.push(result);
		return result;
	}

	template <typename Column>
	diameter_entry_t init_coboundary_and_get_pivot(const diameter_entry_t simplex,
	                                               Column& working_coboundary, const index_t& dim,
	                                               entry_hash_map& pivot_column_index) {
		static simplex_coboundary_enumerator cofacets(*this);
		bool check_for_emergent_pair = true;
		cofacet_entries.clear();
		cofacets.set_simplex(simplex, dim);
		while (cofacets.has_next()) {
			diameter_entry_t cofacet = cofacets.next();
			if (get_diameter(cofacet) <= threshold) {
				cofacet_entries.push_back(cofacet);
				if (check_for_emergent_pair && (get_diameter(simplex) == get_diameter(cofacet))) {
					if ((pivot_column_index.find(get_entry(cofacet)) == pivot_column_index.end()) &&
					    (get_index(get_zero_apparent_facet(cofacet, dim + 1)) == -1)) {
						COUNT_WORK_IN(dim, emergent, 1);
						return cofacet;
					}
					check_for_emergent_pair = false;
				}
			}
		}
		for (auto cofacet : cofacet_entries) working_coboundary.push(cofacet);
		COUNT_WORK_IN(dim, pushes, cofacet_entries.size());
		return get_pivot(working_coboundary);
	}

#ifdef STREAM_COBOUNDARIES
	diameter_entry_t init_coboundary_and_get_pivot(const diameter_entry_t simplex,
	                                               coboundary_streams& working_coboundary,
	                                               const index_t& dim,
	                                               entry_hash_map& pivot_column_index) {
#ifdef CHECK_STREAMS
		{
			coboundary_streams check(*this);
			const index_t t = check.add_stream(simplex, dim);
			std::vector<diameter_entry_t> streamed, enumerated;
			diameter_entry_t c;
			bool bound;
			while (check.next(t, c, bound))
				if (!bound) streamed.push_back(c);
			simplex_coboundary_enumerator cofacets(*this);
			cofacets.set_simplex(simplex, dim);
			std::vector<index_t> cv(dim + 2), ordered(dim + 2);
			while (cofacets.has_next()) {
				c = cofacets.next();
				if (get_diameter(c) > threshold) continue;
#ifdef SKIP_SIMPLICES_WITH_CHILD
				get_simplex_vertices(get_index(c), dim + 1, n, cv.begin());
				const index_t a = order.edges[get_diameter(c)].first,
				              b = order.edges[get_diameter(c)].second;
				ordered[0] = a;
				ordered[1] = b;
				for (index_t i = 0, j = 2; i < dim + 2; ++i)
					if (cv[i] != a && cv[i] != b) ordered[j++] = cv[i];
				if (has_child(ordered.data(), dim + 2, get_diameter(c))) continue;
#endif
				enumerated.push_back(c);
			}
			std::sort(enumerated.begin(), enumerated.end(), [](const diameter_entry_t& x, const diameter_entry_t& y) { return greater_diameter_or_smaller_index(y, x); });
			bool ok = streamed.size() == enumerated.size();
			for (size_t i = 0; ok && i < streamed.size(); ++i) ok = streamed[i] == enumerated[i];
			if (!ok) {
				std::cerr << "stream mismatch dim " << dim << " simplex " << get_index(simplex) << " diam " << get_diameter(simplex) << "\n streamed:";
				for (auto x : streamed) std::cerr << " (" << get_diameter(x) << "," << get_index(x) << "," << get_coefficient(x) << ")";
				std::cerr << "\n enumerated:";
				for (auto x : enumerated) std::cerr << " (" << get_diameter(x) << "," << get_index(x) << "," << get_coefficient(x) << ")";
				std::cerr << std::endl;
				exit(1);
			}
		}
#endif
		const index_t s = working_coboundary.add_stream(simplex, dim);
		diameter_entry_t cofacet;
		bool bound;
		do
			if (!working_coboundary.next(s, cofacet, bound)) return diameter_entry_t(-1);
		while (bound);
		if ((get_diameter(simplex) == get_diameter(cofacet)) &&
		    (pivot_column_index.find(get_entry(cofacet)) == pivot_column_index.end()) &&
		    (get_index(get_zero_apparent_facet(cofacet, dim + 1)) == -1)) {
			COUNT_WORK_IN(dim, emergent, 1);
			return cofacet;
		}
		working_coboundary.push_head(cofacet, s);
		return get_pivot(working_coboundary);
	}

	template <typename Column>
	void add_simplex_coboundary(const diameter_entry_t simplex, const index_t& dim,
	                            Column& working_reduction_column,
	                            coboundary_streams& working_coboundary) {
		working_reduction_column.push(simplex);
		const index_t s = working_coboundary.add_stream(simplex, dim);
		diameter_entry_t cofacet;
		bool bound;
		if (working_coboundary.next(s, cofacet, bound))
			working_coboundary.push_head(cofacet, s, bound);
	}
#endif

	template <typename Column>
	void add_simplex_coboundary(const diameter_entry_t simplex, const index_t& dim,
	                            Column& working_reduction_column, Column& working_coboundary) {
		static simplex_coboundary_enumerator cofacets(*this);
		working_reduction_column.push(simplex);
		cofacets.set_simplex(simplex, dim);
		while (cofacets.has_next()) {
			diameter_entry_t cofacet = cofacets.next();
			if (get_diameter(cofacet) <= threshold) {
				working_coboundary.push(cofacet);
				COUNT_WORK_IN(dim, pushes, 1);
			}
		}
	}

	template <typename Column, typename Coboundary>
	void add_coboundary(compressed_sparse_matrix<diameter_entry_t>& reduction_matrix,
	                    const std::vector<diameter_index_t>& columns_to_reduce,
	                    const size_t index_column_to_add, const coefficient_t factor,
	                    const size_t& dim, Column& working_reduction_column,
	                    Coboundary& working_coboundary) {
		diameter_entry_t column_to_add(columns_to_reduce[index_column_to_add], factor);
		add_simplex_coboundary(column_to_add, dim, working_reduction_column, working_coboundary);

		for (diameter_entry_t simplex : reduction_matrix.subrange(index_column_to_add)) {
			set_coefficient(simplex, get_coefficient(simplex) * factor % modulus);
			add_simplex_coboundary(simplex, dim, working_reduction_column, working_coboundary);
		}
	}

	void compute_pairs(const std::vector<diameter_index_t>& columns_to_reduce,
	                   entry_hash_map& pivot_column_index, const index_t dim) {

#ifdef PRINT_PERSISTENCE_PAIRS
		std::cout << "persistence intervals in dim " << dim << ":" << std::endl;
#endif

		compressed_sparse_matrix<diameter_entry_t> reduction_matrix;
		
#ifdef INDICATE_PROGRESS
		std::chrono::steady_clock::time_point next = std::chrono::steady_clock::now() + time_step;
#endif
		COUNT_WORK_IN(dim, columns, columns_to_reduce.size());
#ifdef STREAM_COBOUNDARIES
		coboundary_streams working_coboundary(*this);
#endif
		for (size_t index_column_to_reduce = 0; index_column_to_reduce < columns_to_reduce.size();
		     ++index_column_to_reduce) {

			diameter_entry_t column_to_reduce(columns_to_reduce[index_column_to_reduce], 1);
			value_t diameter = get_length(get_diameter(column_to_reduce));

			reduction_matrix.append_column();

#ifdef STREAM_COBOUNDARIES
			std::priority_queue<diameter_entry_t, std::vector<diameter_entry_t>,
			                    greater_diameter_or_smaller_index_comp<diameter_entry_t>>
			    working_reduction_column;
			working_coboundary.clear();
#else
			std::priority_queue<diameter_entry_t, std::vector<diameter_entry_t>,
			                    greater_diameter_or_smaller_index_comp<diameter_entry_t>>
			    working_reduction_column, working_coboundary;
#endif

			diameter_entry_t e, pivot = init_coboundary_and_get_pivot(
			                        column_to_reduce, working_coboundary, dim, pivot_column_index);

			while (true) {
#ifdef INDICATE_PROGRESS
				if (std::chrono::steady_clock::now() > next) {
					std::cerr << clear_line << "reducing column " << index_column_to_reduce + 1
					          << "/" << columns_to_reduce.size() << " (diameter " << diameter << ")"
					          << std::flush;
					next = std::chrono::steady_clock::now() + time_step;
				}
#endif
				if (get_index(pivot) != -1) {
					auto pair = pivot_column_index.find(get_entry(pivot));
					if (pair != pivot_column_index.end()) {
						entry_t other_pivot = pair->first;
						index_t index_column_to_add = pair->second;
						coefficient_t factor =
						    modulus - get_coefficient(pivot) *
						                  multiplicative_inverse[get_coefficient(other_pivot)] %
						                  modulus;

#ifdef FOREST_STREAMS
						working_coboundary.set_floor(pivot);
#endif
						add_coboundary(reduction_matrix, columns_to_reduce, index_column_to_add,
						               factor, dim, working_reduction_column, working_coboundary);
						COUNT_WORK_IN(dim, additions, 1);

						pivot = get_pivot(working_coboundary);
					} else if (get_index(e = get_zero_apparent_facet(pivot, dim + 1)) != -1) {
						set_coefficient(e, modulus - get_coefficient(e));

#ifdef FOREST_STREAMS
						working_coboundary.set_floor(pivot);
#endif
						add_simplex_coboundary(e, dim, working_reduction_column, working_coboundary);
						COUNT_WORK_IN(dim, apparent_additions, 1);

						pivot = get_pivot(working_coboundary);
					} else {
#ifdef PRINT_PERSISTENCE_PAIRS
						value_t death = get_length(get_diameter(pivot));
						if (death > diameter * ratio) {
#ifdef INDICATE_PROGRESS
							std::cerr << clear_line << std::flush;
#endif
							std::cout << " [" << diameter << "," << death << ")" << std::endl;
						}
#endif
						pivot_column_index.insert({get_entry(pivot), index_column_to_reduce});

						while (true) {
							diameter_entry_t e = pop_pivot(working_reduction_column);
							if (get_index(e) == -1) break;
							assert(get_coefficient(e) > 0);
							reduction_matrix.push_back(e);
						}
						break;
					}
				} else {
#ifdef PRINT_PERSISTENCE_PAIRS
#ifdef INDICATE_PROGRESS
					std::cerr << clear_line << std::flush;
#endif
					std::cout << " [" << diameter << ", )" << std::endl;
#endif
					break;
				}
			}
		}
#ifdef STREAM_COBOUNDARIES
		COUNT_WORK_IN(dim, pushes, working_coboundary.heads);
		COUNT_WORK_IN(dim, bounds, working_coboundary.bounds);
#endif
#ifdef INDICATE_PROGRESS
		std::cerr << clear_line << std::flush;
#endif
	}

#ifdef EDGE_LEXICOGRAPHIC
	// the edges in the edge order
	std::vector<diameter_index_t> get_edges() {
		std::vector<diameter_index_t> edges;
		edges.reserve(order.edges.size() - 1);
		for (diameter_t p = 1; p < order.edges.size(); ++p)
			edges.push_back({p, get_edge_index(order.edges[p].first, order.edges[p].second)});
		return edges;
	}
#else
	std::vector<diameter_index_t> get_edges();
#endif

	void compute_barcodes() {
		std::vector<diameter_index_t> simplices, columns_to_reduce;
#ifdef COUNT_WORK
		work.assign(dim_max + 2, work_count());
#endif

		compute_dim_0_pairs(simplices, columns_to_reduce);

		for (index_t dim = 1; dim <= dim_max; ++dim) {
			entry_hash_map pivot_column_index;
			pivot_column_index.reserve(columns_to_reduce.size());

			compute_pairs(columns_to_reduce, pivot_column_index, dim);

			if (dim < dim_max)
				assemble_columns_to_reduce(simplices, columns_to_reduce, pivot_column_index,
				                           dim + 1);
		}
#ifdef COUNT_WORK
		for (index_t dim = 1; dim <= dim_max; ++dim)
			std::cerr << "work in dim " << dim << ": simplices " << work[dim].simplices
			          << " apparent " << work[dim].apparent << " cleared " << work[dim].cleared
			          << " columns " << work[dim].columns << " sorted " << work[dim].sorted
			          << " emergent " << work[dim].emergent << " additions "
			          << work[dim].additions << " apparent_additions "
			          << work[dim].apparent_additions << " pushes " << work[dim].pushes
			          << " bounds " << work[dim].bounds << std::endl;
#endif
	}
};

template <> class ripser<compressed_lower_diameter_matrix>::simplex_coboundary_enumerator {
	index_t idx_below, idx_above, j, k;
	std::vector<index_t> vertices;
	diameter_entry_t simplex;
	const coefficient_t modulus;
	const compressed_lower_diameter_matrix& dist;
	const binomial_coeff_table& binomial_coeff;
	const ripser& parent;

public:
	simplex_coboundary_enumerator(const diameter_entry_t _simplex, const index_t _dim,
	                              const ripser& _parent)
	    : modulus(_parent.modulus), dist(_parent.dist),
	      binomial_coeff(_parent.binomial_coeff), parent(_parent) {
		if (get_index(_simplex) != -1)
			parent.get_simplex_vertices(get_index(_simplex), _dim, parent.n, vertices.rbegin());
	}

	simplex_coboundary_enumerator(const ripser& _parent) : modulus(_parent.modulus), dist(_parent.dist),
	binomial_coeff(_parent.binomial_coeff), parent(_parent) {}

	void set_simplex(const diameter_entry_t _simplex, const index_t _dim) {
		idx_below = get_index(_simplex);
		idx_above = 0;
		j = parent.n - 1;
		k = _dim + 1;
		simplex = _simplex;
		vertices.resize(_dim + 1);
		parent.get_simplex_vertices(get_index(_simplex), _dim, parent.n, vertices.rbegin());
	}

	bool has_next(bool all_cofacets = true) {
		return (j >= k && (all_cofacets || binomial_coeff(j, k) > idx_below));
	}

	diameter_entry_t next() {
		while ((binomial_coeff(j, k) <= idx_below)) {
			idx_below -= binomial_coeff(j, k);
			idx_above += binomial_coeff(j, k + 1);
			--j;
			--k;
			assert(k != -1);
		}
		diameter_t cofacet_diameter = get_diameter(simplex);
		for (index_t i : vertices) cofacet_diameter = std::max(cofacet_diameter, dist(j, i));
		index_t cofacet_index = idx_above + binomial_coeff(j--, k + 1) + idx_below;
		coefficient_t cofacet_coefficient =
		    (k & 1 ? modulus - 1 : 1) * get_coefficient(simplex) % modulus;
		return diameter_entry_t(cofacet_diameter, cofacet_index, cofacet_coefficient);
	}
};

template <> class ripser<sparse_diameter_matrix>::simplex_coboundary_enumerator {
	index_t idx_below, idx_above, k;
	std::vector<index_t> vertices;
	diameter_entry_t simplex;
	const coefficient_t modulus;
	const sparse_diameter_matrix& dist;
	const binomial_coeff_table& binomial_coeff;
	std::vector<std::vector<index_diameter_t>::const_reverse_iterator> neighbor_it;
	std::vector<std::vector<index_diameter_t>::const_reverse_iterator> neighbor_end;
	index_diameter_t neighbor;
	const ripser& parent;

public:
	simplex_coboundary_enumerator(const diameter_entry_t _simplex, const index_t _dim,
	                              const ripser& _parent)
	    : modulus(_parent.modulus), dist(_parent.dist),
	      binomial_coeff(_parent.binomial_coeff), parent(_parent) {
		if (get_index(_simplex) != -1) set_simplex(_simplex, _dim);
	}

	simplex_coboundary_enumerator(const ripser& _parent)
	    : modulus(_parent.modulus), dist(_parent.dist),
	binomial_coeff(_parent.binomial_coeff), parent(_parent) {}

	void set_simplex(const diameter_entry_t _simplex, const index_t _dim) {
		idx_below = get_index(_simplex);
		idx_above = 0;
		k = _dim + 1;
		simplex = _simplex;
		vertices.resize(_dim + 1);
		parent.get_simplex_vertices(idx_below, _dim, parent.n, vertices.rbegin());

		neighbor_it.resize(_dim + 1);
		neighbor_end.resize(_dim + 1);
		for (index_t i = 0; i <= _dim; ++i) {
			auto v = vertices[i];
			neighbor_it[i] = dist.neighbors[v].rbegin();
			neighbor_end[i] = dist.neighbors[v].rend();
		}
	}

	bool has_next(bool all_cofacets = true) {
		for (auto &it0 = neighbor_it[0], &end0 = neighbor_end[0]; it0 != end0; ++it0) {
			neighbor = *it0;
			for (size_t idx = 1; idx < neighbor_it.size(); ++idx) {
				auto &it = neighbor_it[idx], end = neighbor_end[idx];
				while (get_index(*it) > get_index(neighbor))
					if (++it == end) return false;
				if (get_index(*it) != get_index(neighbor))
					goto continue_outer;
				else
					neighbor = std::max(neighbor, *it);
			}
			while (k > 0 && vertices[k - 1] > get_index(neighbor)) {
				if (!all_cofacets) return false;
				idx_below -= binomial_coeff(vertices[k - 1], k);
				idx_above += binomial_coeff(vertices[k - 1], k + 1);
				--k;
			}
			return true;
		continue_outer:;
		}
		return false;
	}

	diameter_entry_t next() {
		++neighbor_it[0];
		diameter_t cofacet_diameter = std::max(get_diameter(simplex), get_diameter(neighbor));
		index_t cofacet_index = idx_above + binomial_coeff(get_index(neighbor), k + 1) + idx_below;
		coefficient_t cofacet_coefficient =
		    (k & 1 ? modulus - 1 : 1) * get_coefficient(simplex) % modulus;
		return diameter_entry_t(cofacet_diameter, cofacet_index, cofacet_coefficient);
	}
};

#ifdef SCAN_APPARENT_PAIRS
template <>
index_t ripser<compressed_lower_diameter_matrix>::get_max_extension(
    const std::vector<index_t>& vertices, const diameter_t diameter, const index_t bound) const {
	index_t k = vertices.size();
	for (index_t u = n - 1; u > bound; --u) {
		while (k > 0 && vertices[k - 1] > u) --k;
		if (k > 0 && vertices[k - 1] == u) continue;
		for (index_t v : vertices)
			if (dist(u, v) > diameter) goto continue_outer;
		return u;
	continue_outer:;
	}
	return -1;
}

template <>
index_t ripser<sparse_diameter_matrix>::get_max_extension(const std::vector<index_t>& vertices,
                                                          const diameter_t diameter,
                                                          const index_t bound) const {
	const index_t k = vertices.size();
	neighbor_it.resize(k);
	neighbor_end.resize(k);
	for (index_t i = 0; i < k; ++i) {
		neighbor_it[i] = dist.neighbors[vertices[i]].rbegin();
		neighbor_end[i] = dist.neighbors[vertices[i]].rend();
	}
	for (auto &it0 = neighbor_it[0], &end0 = neighbor_end[0]; it0 != end0; ++it0) {
		const index_t u = get_index(*it0);
		if (u <= bound) return -1;
		if (get_diameter(*it0) > diameter) continue;
		for (index_t i = 1; i < k; ++i) {
			auto &it = neighbor_it[i], &end = neighbor_end[i];
			while (get_index(*it) > u)
				if (++it == end) return -1;
			if (get_index(*it) != u || get_diameter(*it) > diameter) goto continue_outer;
		}
		return u;
	continue_outer:;
	}
	return -1;
}
#endif


#ifdef ENUMERATE_COLUMNS_IN_ORDER
template <>
void ripser<compressed_lower_diameter_matrix>::get_extensions_below(
    const std::vector<index_t>& vertices, const diameter_t diameter, const index_t bound,
    std::vector<index_t>& extensions) const {
	extensions.clear();
	const index_t k = vertices.size();
	for (index_t u = 0, i = 0; u < bound; ++u) {
		while (i < k && vertices[i] < u) ++i;
		if (i < k && vertices[i] == u) continue;
		for (index_t v : vertices)
			if (dist(u, v) > diameter) goto continue_outer;
		extensions.push_back(u);
	continue_outer:;
	}
}

template <>
void ripser<sparse_diameter_matrix>::get_extensions_below(const std::vector<index_t>& vertices,
                                                          const diameter_t diameter,
                                                          const index_t bound,
                                                          std::vector<index_t>& extensions) const {
	extensions.clear();
	const index_t k = vertices.size();
	std::vector<std::vector<index_diameter_t>::const_iterator> it(k), end(k);
	for (index_t i = 0; i < k; ++i) {
		it[i] = dist.neighbors[vertices[i]].begin();
		end[i] = dist.neighbors[vertices[i]].end();
	}
	for (; it[0] != end[0]; ++it[0]) {
		const index_t u = get_index(*it[0]);
		if (u >= bound) return;
		if (get_diameter(*it[0]) > diameter) continue;
		for (index_t i = 1; i < k; ++i) {
			while (get_index(*it[i]) < u)
				if (++it[i] == end[i]) return;
			if (get_index(*it[i]) != u || get_diameter(*it[i]) > diameter) goto continue_outer;
		}
		extensions.push_back(u);
	continue_outer:;
	}
}
#endif

#ifndef EDGE_LEXICOGRAPHIC
template <> std::vector<diameter_index_t> ripser<compressed_lower_diameter_matrix>::get_edges() {
	std::vector<diameter_index_t> edges;
	std::vector<index_t> vertices(2);
	for (index_t index = binomial_coeff(n, 2); index-- > 0;) {
		get_simplex_vertices(index, 1, dist.size(), vertices.rbegin());
		diameter_t length = dist(vertices[0], vertices[1]);
		if (length <= threshold) edges.push_back({length, index});
	}
	return edges;
}

template <> std::vector<diameter_index_t> ripser<sparse_diameter_matrix>::get_edges() {
	std::vector<diameter_index_t> edges;
	for (index_t i = 0; i < n; ++i)
		for (auto n : dist.neighbors[i]) {
			index_t j = get_index(n);
			if (i > j) edges.push_back({get_diameter(n), get_edge_index(i, j)});
		}
	return edges;
}
#endif

enum file_format {
	LOWER_DISTANCE_MATRIX,
	UPPER_DISTANCE_MATRIX,
	DISTANCE_MATRIX,
	POINT_CLOUD,
	DIPHA,
	SPARSE,
	BINARY
};

static const uint16_t endian_check(0xff00);
static const bool is_big_endian = *reinterpret_cast<const uint8_t*>(&endian_check);

template <typename T> T read(std::istream& input_stream) {
	T result;
	char* p = reinterpret_cast<char*>(&result);
	if (input_stream.read(p, sizeof(T)).gcount() != sizeof(T)) return T();
	if (is_big_endian) std::reverse(p, p + sizeof(T));
	return result;
}

euclidean_distance_matrix read_point_cloud(std::istream& input_stream) {
	std::vector<std::vector<value_t>> points;

	std::string line;
	value_t value;
	while (std::getline(input_stream, line)) {
		std::vector<value_t> point;
		std::istringstream s(line);
		while (s >> value) {
			point.push_back(value);
			s.ignore();
		}
		if (!point.empty()) points.push_back(point);
		assert(point.size() == points.front().size());
	}

	euclidean_distance_matrix eucl_dist(std::move(points));
	index_t n = eucl_dist.size();
	std::cout << "point cloud with " << n << " points in dimension "
	          << eucl_dist.points.front().size() << std::endl;

	return eucl_dist;
}

sparse_distance_matrix read_sparse_distance_matrix(std::istream& input_stream) {
	std::vector<std::vector<sparse_distance_matrix::neighbor_t>> neighbors;
	index_t num_edges = 0;

	std::string line;
	while (std::getline(input_stream, line)) {
		std::istringstream s(line);
		size_t i, j;
		value_t value;
		s >> i;
		s.ignore();
		s >> j;
		s.ignore();
		s >> value;
		s.ignore();
		if (i != j) {
			neighbors.resize(std::max({neighbors.size(), i + 1, j + 1}));
			neighbors[i].push_back({j, value});
			neighbors[j].push_back({i, value});
			++num_edges;
		}
	}

	for (size_t i = 0; i < neighbors.size(); ++i)
		std::sort(neighbors[i].begin(), neighbors[i].end());

	return sparse_distance_matrix(std::move(neighbors), num_edges);
}

compressed_lower_distance_matrix read_lower_distance_matrix(std::istream& input_stream) {
	std::vector<value_t> distances;
	value_t value;
	while (input_stream >> value) {
		distances.push_back(value);
		input_stream.ignore();
	}

	return compressed_lower_distance_matrix(std::move(distances));
}

compressed_lower_distance_matrix read_upper_distance_matrix(std::istream& input_stream) {
	std::vector<value_t> distances;
	value_t value;
	while (input_stream >> value) {
		distances.push_back(value);
		input_stream.ignore();
	}

	return compressed_lower_distance_matrix(compressed_upper_distance_matrix(std::move(distances)));
}

compressed_lower_distance_matrix read_distance_matrix(std::istream& input_stream) {
	std::vector<value_t> distances;

	std::string line;
	value_t value;
	for (int i = 0; std::getline(input_stream, line); ++i) {
		std::istringstream s(line);
		for (int j = 0; j < i && s >> value; ++j) {
			distances.push_back(value);
			s.ignore();
		}
	}

	return compressed_lower_distance_matrix(std::move(distances));
}

compressed_lower_distance_matrix read_dipha(std::istream& input_stream) {
	if (read<int64_t>(input_stream) != 8067171840) {
		std::cerr << "input is not a Dipha file (magic number: 8067171840)" << std::endl;
		exit(-1);
	}

	if (read<int64_t>(input_stream) != 7) {
		std::cerr << "input is not a Dipha distance matrix (file type: 7)" << std::endl;
		exit(-1);
	}

	index_t n = read<int64_t>(input_stream);

	std::vector<value_t> distances;

	for (int i = 0; i < n; ++i)
		for (int j = 0; j < n; ++j)
			if (i > j)
				distances.push_back(read<double>(input_stream));
			else
				read<double>(input_stream);

	return compressed_lower_distance_matrix(std::move(distances));
}

compressed_lower_distance_matrix read_binary(std::istream& input_stream) {
	std::vector<char> bytes;
	input_stream.seekg(0, std::ios::end);
	const std::streampos size = input_stream.tellg();
	if (size > 0) {
		// a seekable stream: read it in one call
		bytes.resize(size_t(size));
		input_stream.seekg(0, std::ios::beg);
		input_stream.read(bytes.data(), size);
	} else {
		input_stream.clear();
		bytes.assign(std::istreambuf_iterator<char>(input_stream), std::istreambuf_iterator<char>());
	}
	std::vector<value_t> distances(bytes.size() / sizeof(value_t));
	std::memcpy(distances.data(), bytes.data(), distances.size() * sizeof(value_t));
	if (is_big_endian)
		for (value_t& d : distances) {
			char* p = reinterpret_cast<char*>(&d);
			std::reverse(p, p + sizeof(value_t));
		}
	return compressed_lower_distance_matrix(std::move(distances));
}

compressed_lower_distance_matrix read_file(std::istream& input_stream, const file_format format) {
	switch (format) {
	case LOWER_DISTANCE_MATRIX:
		return read_lower_distance_matrix(input_stream);
	case UPPER_DISTANCE_MATRIX:
		return read_upper_distance_matrix(input_stream);
	case DISTANCE_MATRIX:
		return read_distance_matrix(input_stream);
	case POINT_CLOUD:
		return read_point_cloud(input_stream);
	case DIPHA:
		return read_dipha(input_stream);
	default:
		return read_binary(input_stream);
	}
}

#ifdef EDGE_LEXICOGRAPHIC
// The edge order: by length, and then by decreasing index, that is, lexicographically by
// decreasing larger vertex and decreasing smaller vertex.

// Unsigned keys that compare as the lengths do.
inline uint32_t length_key(const value_t length) {
	uint32_t bits;
	std::memcpy(&bits, &length, sizeof(bits));
	return (bits & 0x80000000u) ? ~bits : (bits | 0x80000000u);
}

// Given the lengths and the vertices (the larger first) of the edges at most the threshold, in
// increasing order of their indices, return the edge order and the position of each edge. The
// edges are sorted by a stable radix sort on their lengths, starting from decreasing indices.
std::vector<diameter_t> sort_edges(const std::vector<value_t>& lengths,
                                   const std::vector<std::pair<uint32_t, uint32_t>>& vertices,
                                   edge_order& order) {
	const size_t m = lengths.size();
	if (m >= std::numeric_limits<diameter_t>::max())
		throw std::overflow_error("too many edges for positions of type diameter_t");
	std::vector<uint32_t> keys(m), ids(m), sorted(m);
	for (size_t e = 0; e < m; ++e) {
		keys[e] = length_key(lengths[e]);
		ids[e] = uint32_t(m - 1 - e);
	}
	std::vector<size_t> count(1 << 16);
	for (int shift = 0; shift < 32; shift += 16) {
		std::fill(count.begin(), count.end(), 0);
		for (uint32_t e : ids) ++count[(keys[e] >> shift) & 0xffff];
		if (m && count[(keys[ids[0]] >> shift) & 0xffff] == m) continue;
		for (size_t d = 0, total = 0; d < count.size(); ++d) {
			const size_t c = count[d];
			count[d] = total;
			total += c;
		}
		for (uint32_t e : ids) sorted[count[(keys[e] >> shift) & 0xffff]++] = e;
		ids.swap(sorted);
	}
	std::vector<diameter_t> position(m);
	order.lengths.resize(m + 1);
	order.edges.resize(m + 1);
	order.lengths[0] = 0;
	order.edges[0] = {0, 0};
	for (size_t p = 1; p <= m; ++p) {
		const uint32_t e = ids[p - 1];
		order.lengths[p] = lengths[e];
		order.edges[p] = vertices[e];
		position[e] = diameter_t(p);
	}
	order.threshold = diameter_t(m);
	return position;
}

// The edges at most the threshold of a lower triangular matrix, in increasing order of their
// indices.
void get_edges(const compressed_lower_distance_matrix& dist, const value_t threshold,
               std::vector<value_t>& lengths, std::vector<std::pair<uint32_t, uint32_t>>& vertices) {
	for (uint32_t i = 1; i < dist.size(); ++i)
		for (uint32_t j = 0; j < i; ++j)
			if (dist(i, j) <= threshold) {
				lengths.push_back(dist(i, j));
				vertices.push_back({i, j});
			}
}

// The neighbor lists of the positions of the edges, each in increasing order of the neighbors:
// listing the edges in increasing order of their indices appends to each list first its smaller
// neighbors and then its larger ones, in increasing order.
sparse_diameter_matrix get_neighbors(const size_t n,
                                     const std::vector<std::pair<uint32_t, uint32_t>>& vertices,
                                     const std::vector<diameter_t>& position) {
	std::vector<size_t> degree(n, 0);
	for (const auto& e : vertices) ++degree[e.first], ++degree[e.second];
	std::vector<std::vector<sparse_diameter_matrix::neighbor_t>> neighbors(n);
	for (size_t v = 0; v < n; ++v) neighbors[v].reserve(degree[v]);
	for (size_t e = 0; e < vertices.size(); ++e) {
		neighbors[vertices[e].first].push_back({vertices[e].second, position[e]});
		neighbors[vertices[e].second].push_back({vertices[e].first, position[e]});
	}
	return sparse_diameter_matrix(std::move(neighbors), 2 * vertices.size());
}

compressed_lower_diameter_matrix get_positions(const compressed_lower_distance_matrix& dist,
                                               const value_t threshold, edge_order& order) {
	std::vector<value_t> lengths;
	std::vector<std::pair<uint32_t, uint32_t>> vertices;
	get_edges(dist, threshold, lengths, vertices);
	const std::vector<diameter_t> position = sort_edges(lengths, vertices, order);
	std::vector<diameter_t> positions(dist.size() * (dist.size() - 1) / 2,
	                                  max_value<diameter_t>());
	for (size_t e = 0; e < vertices.size(); ++e) {
		const size_t i = vertices[e].first, j = vertices[e].second;
		positions[i * (i - 1) / 2 + j] = position[e];
	}
	return compressed_lower_diameter_matrix(std::move(positions));
}

// For a lower triangular matrix with a threshold, the neighbor lists of the positions of the edges
// at most the threshold, without a sparse matrix of lengths in between.
sparse_diameter_matrix get_sparse_positions(const compressed_lower_distance_matrix& dist,
                                            const value_t threshold, edge_order& order) {
	std::vector<value_t> lengths;
	std::vector<std::pair<uint32_t, uint32_t>> vertices;
	get_edges(dist, threshold, lengths, vertices);
	const std::vector<diameter_t> position = sort_edges(lengths, vertices, order);
	return get_neighbors(dist.size(), vertices, position);
}

sparse_diameter_matrix get_positions(const sparse_distance_matrix& dist, const value_t threshold,
                                     edge_order& order) {
	std::vector<value_t> lengths;
	std::vector<std::pair<uint32_t, uint32_t>> vertices;
	std::vector<sparse_distance_matrix::neighbor_t> smaller;
	for (uint32_t i = 0; i < dist.size(); ++i) {
		smaller.clear();
		for (const auto& neighbor : dist.neighbors[i])
			if (neighbor.first < i && neighbor.second <= threshold) smaller.push_back(neighbor);
		std::sort(smaller.begin(), smaller.end());
		for (const auto& neighbor : smaller) {
			lengths.push_back(neighbor.second);
			vertices.push_back({i, uint32_t(neighbor.first)});
		}
	}
	const std::vector<diameter_t> position = sort_edges(lengths, vertices, order);
	return get_neighbors(dist.size(), vertices, position);
}
#endif

template <typename DistanceMatrix>
void run_ripser(DistanceMatrix dist, const index_t dim_max, const value_t threshold,
                const float ratio, const coefficient_t modulus) {
#ifdef EDGE_LEXICOGRAPHIC
	edge_order order;
	auto positions = get_positions(dist, threshold, order);
	{ DistanceMatrix released(std::move(dist)); }
	ripser<decltype(positions)>(std::move(positions), dim_max, std::move(order), ratio, modulus)
	    .compute_barcodes();
#else
	ripser<DistanceMatrix>(std::move(dist), dim_max, threshold, ratio, modulus).compute_barcodes();
#endif
}

void print_usage_and_exit(int exit_code) {
	std::cerr
	    << "Usage: "
	    << "ripser "
	    << "[options] [filename]" << std::endl
	    << std::endl
	    << "Options:" << std::endl
	    << std::endl
	    << "  --help           print this screen" << std::endl
	    << "  --format         use the specified file format for the input. Options are:"
	    << std::endl
	    << "                     lower-distance (lower triangular distance matrix)"
	    << std::endl
	    << "                     upper-distance (upper triangular distance matrix)" << std::endl
	    << "         (default:)  distance       (distance matrix; only lower triangular part is read)" << std::endl
	    << "                     point-cloud    (point cloud in Euclidean space)" << std::endl
	    << "                     dipha          (distance matrix in DIPHA file format)" << std::endl
	    << "                     sparse         (sparse distance matrix in sparse triplet format)"
	    << std::endl
	    << "                     binary         (lower triangular distance matrix in binary format)"
	    << std::endl
	    << "  --dim <k>        compute persistent homology up to dimension k" << std::endl
	    << "  --threshold <t>  compute Rips complexes up to diameter t" << std::endl
#ifdef USE_COEFFICIENTS
	    << "  --modulus <p>    compute homology with coefficients in the prime field Z/pZ"
	    << std::endl
#endif
	    << "  --ratio <r>      only show persistence pairs with death/birth ratio > r" << std::endl
	    << std::endl;
	exit(exit_code);
}

int main(int argc, char** argv) {
	const char* filename = nullptr;

	file_format format = DISTANCE_MATRIX;

	index_t dim_max = 1;
	value_t threshold = std::numeric_limits<value_t>::max();
	float ratio = 1;
	coefficient_t modulus = 2;

	for (index_t i = 1; i < argc; ++i) {
		const std::string arg(argv[i]);
		if (arg == "--help") {
			print_usage_and_exit(0);
		} else if (arg == "--dim") {
			std::string parameter = std::string(argv[++i]);
			size_t next_pos;
			dim_max = std::stol(parameter, &next_pos);
			if (next_pos != parameter.size()) print_usage_and_exit(-1);
		} else if (arg == "--threshold") {
			std::string parameter = std::string(argv[++i]);
			size_t next_pos;
			threshold = std::stof(parameter, &next_pos);
			if (next_pos != parameter.size()) print_usage_and_exit(-1);
		} else if (arg == "--ratio") {
			std::string parameter = std::string(argv[++i]);
			size_t next_pos;
			ratio = std::stof(parameter, &next_pos);
			if (next_pos != parameter.size()) print_usage_and_exit(-1);
		} else if (arg == "--format") {
			std::string parameter = std::string(argv[++i]);
			if (parameter.rfind("lower", 0) == 0)
				format = LOWER_DISTANCE_MATRIX;
			else if (parameter.rfind("upper", 0) == 0)
				format = UPPER_DISTANCE_MATRIX;
			else if (parameter.rfind("dist", 0) == 0)
				format = DISTANCE_MATRIX;
			else if (parameter.rfind("point", 0) == 0)
				format = POINT_CLOUD;
			else if (parameter == "dipha")
				format = DIPHA;
			else if (parameter == "sparse")
				format = SPARSE;
			else if (parameter == "binary")
				format = BINARY;
			else
				print_usage_and_exit(-1);
#ifdef USE_COEFFICIENTS
		} else if (arg == "--modulus") {
			std::string parameter = std::string(argv[++i]);
			size_t next_pos;
			modulus = std::stol(parameter, &next_pos);
			if (next_pos != parameter.size() || !is_prime(modulus)) print_usage_and_exit(-1);
#endif
		} else {
			if (filename) { print_usage_and_exit(-1); }
			filename = argv[i];
		}
	}

	std::ifstream file_stream(filename);
	if (filename && file_stream.fail()) {
		std::cerr << "couldn't open file " << filename << std::endl;
		exit(-1);
	}

	if (format == SPARSE) {
		sparse_distance_matrix dist =
		    read_sparse_distance_matrix(filename ? file_stream : std::cin);
		std::cout << "sparse distance matrix with " << dist.size() << " points and "
		          << dist.num_edges << "/" << (dist.size() * (dist.size() - 1)) / 2 << " entries"
		          << std::endl;

		run_ripser(std::move(dist), dim_max, threshold, ratio, modulus);
	} else if (format == POINT_CLOUD && threshold < std::numeric_limits<value_t>::max()) {
		sparse_distance_matrix dist(read_point_cloud(filename ? file_stream : std::cin), threshold);
		run_ripser(std::move(dist), dim_max, threshold, ratio, modulus);
	} else {
		compressed_lower_distance_matrix dist =
		    read_file(filename ? file_stream : std::cin, format);

		value_t min = std::numeric_limits<value_t>::infinity(),
		        max = -std::numeric_limits<value_t>::infinity(), max_finite = max;
		int num_edges = 0;

		value_t enclosing_radius = std::numeric_limits<value_t>::infinity();
		if (threshold == std::numeric_limits<value_t>::max()) {
			for (size_t i = 0; i < dist.size(); ++i) {
				value_t r_i = -std::numeric_limits<value_t>::infinity();
				for (size_t j = 0; j < dist.size(); ++j) r_i = std::max(r_i, dist(i, j));
				enclosing_radius = std::min(enclosing_radius, r_i);
			}
		}

		for (auto d : dist.distances) {
			min = std::min(min, d);
			max = std::max(max, d);
			if (d != std::numeric_limits<value_t>::infinity()) max_finite = std::max(max_finite, d);
			if (d <= threshold) ++num_edges;
		}
		std::cout << "value range: [" << min << "," << max_finite << "]" << std::endl;

		if (threshold == std::numeric_limits<value_t>::max()) {
			std::cout << "distance matrix with " << dist.size()
			          << " points, using threshold at enclosing radius " << enclosing_radius
			          << std::endl;
			run_ripser(std::move(dist), dim_max, enclosing_radius, ratio, modulus);
		} else {
			std::cout << "sparse distance matrix with " << dist.size() << " points and "
			          << num_edges << "/" << (dist.size() * (dist.size() - 1)) / 2 << " entries"
			          << std::endl;

#ifdef EDGE_LEXICOGRAPHIC
			edge_order order;
			auto positions = get_sparse_positions(dist, threshold, order);
			{ compressed_lower_distance_matrix released(std::move(dist)); }
			ripser<sparse_diameter_matrix>(std::move(positions), dim_max, std::move(order), ratio,
			                               modulus)
			    .compute_barcodes();
#else
			run_ripser(sparse_distance_matrix(std::move(dist), threshold), dim_max, threshold, ratio,
			           modulus);
#endif
		}
		exit(0);
	}
}
