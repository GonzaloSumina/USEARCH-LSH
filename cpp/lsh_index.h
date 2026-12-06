#ifndef LSH_INDEX_H
#define LSH_INDEX_H

#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <cstdint>

using namespace std;

class LSHIndex {
private:
    int dimension;
    int num_tables;
    int hashes_per_table;
    int max_probes;
    float bucket_width;

    vector<vector<float>> data;

    vector<vector<vector<float>>> projections;
    vector<vector<float>> offsets;

    vector<unordered_map<uint64_t, vector<int>>> tables;

    // Calcula los valores discretos de las proyecciones.
    vector<int64_t> project_vector(
        const vector<float>& v,
        int table_id
    ) const;

    // Combina los valores discretos en una clave de 64 bits.
    uint64_t combine_hash(
        const vector<int64_t>& values
    ) const;

public:
    long long total_candidates = 0;
    long long total_unique_candidates = 0;
    long long total_distance_calculations = 0;

    LSHIndex(
        int dimension,
        int num_tables,
        int hashes_per_table,
        float bucket_width,
        int max_probes = 16,
        uint32_t seed = 42
    );

    uint64_t hash_vector(
        const vector<float>& v,
        int table_id
    ) const;

    void add(int id, const vector<float>& v);

    vector<int> search(
        const vector<float>& query,
        int k
    );
};

#endif
