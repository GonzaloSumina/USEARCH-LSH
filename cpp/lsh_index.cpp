#include "lsh_index.h"

#include <iostream>
#include <cmath>
#include <random>
#include <cstdint>
#include <algorithm>
#include <stdexcept>
#include <limits>
#include <functional>

using namespace std;

// Mezcla los bits de un valor de 64 bits.
static uint64_t fmix64(uint64_t h)
{
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    h *= 0xc4ceb9fe1a85ec53ULL;
    h ^= h >> 33;

    return h;
}

LSHIndex::LSHIndex(
    int dimension,
    int num_tables,
    int hashes_per_table,
    float bucket_width,
    int max_probes,
    uint32_t seed
) {
    if (
        dimension <= 0 ||
        num_tables <= 0 ||
        hashes_per_table <= 0 ||
        hashes_per_table > 8 ||
        bucket_width <= 0 ||
        max_probes <= 0
    ) {
        throw invalid_argument("Parametros invalidos para LSH");
    }

    this->dimension = dimension;
    this->num_tables = num_tables;
    this->hashes_per_table = hashes_per_table;
    this->bucket_width = bucket_width;
    this->max_probes = max_probes;

    // Generador reproducible.
    mt19937 generator(seed);

    // Proyecciones gaussianas.
    normal_distribution<float> normal(0.0f, 1.0f);

    // Desplazamientos aleatorios.
    uniform_real_distribution<float> uniform(
        0.0f,
        bucket_width
    );

    projections.resize(num_tables);
    offsets.resize(num_tables);
    tables.resize(num_tables);

    for (int i = 0; i < num_tables; i++) {

        projections[i].resize(hashes_per_table);
        offsets[i].resize(hashes_per_table);

        for (int j = 0; j < hashes_per_table; j++) {

            projections[i][j].resize(dimension);

            for (int d = 0; d < dimension; d++) {
                projections[i][j][d] = normal(generator);
            }

            offsets[i][j] = uniform(generator);
        }
    }
}


// Calcula las proyecciones y las discretiza.
vector<int64_t> LSHIndex::project_vector(
    const vector<float>& v,
    int table_id
) const {

    vector<int64_t> values(hashes_per_table);

    for (int j = 0; j < hashes_per_table; j++) {

        double dot_product = 0.0;

        for (int d = 0; d < dimension; d++) {
            dot_product +=
                static_cast<double>(projections[table_id][j][d]) *
                v[d];
        }

        double projected =
            (dot_product + offsets[table_id][j]) /
            bucket_width;

        double bucket = floor(projected);

        if (
            bucket < static_cast<double>(numeric_limits<int64_t>::min()) ||
            bucket > static_cast<double>(numeric_limits<int64_t>::max())
        ) {
            throw overflow_error("Proyeccion fuera del rango permitido");
        }

        values[j] = static_cast<int64_t>(bucket);
    }

    return values;
}


// Combina las proyecciones discretizadas.
uint64_t LSHIndex::combine_hash(
    const vector<int64_t>& values
) const {

    uint64_t h = 0x9e3779b97f4a7c15ULL;

    for (int64_t value : values) {

        uint64_t x = static_cast<uint64_t>(value);

        x = fmix64(
            x + 0x9e3779b97f4a7c15ULL
        );

        h ^= x + (h << 6) + (h >> 2);
    }

    return fmix64(h);
}


// Obtiene la clave hash de un vector.
uint64_t LSHIndex::hash_vector(
    const vector<float>& v,
    int table_id
) const {

    if (
        static_cast<int>(v.size()) != dimension ||
        table_id < 0 ||
        table_id >= num_tables
    ) {
        throw invalid_argument("Vector o tabla invalida");
    }

    vector<int64_t> values =
        project_vector(v, table_id);

    return combine_hash(values);
}


// Inserta un vector en todas las tablas.
void LSHIndex::add(
    int id,
    const vector<float>& v
) {

    if (static_cast<int>(v.size()) != dimension) {
        throw invalid_argument("Dimension del vector incorrecta");
    }

    if (id < 0) {
        throw invalid_argument("Identificador invalido");
    }

    if (id >= static_cast<int>(data.size())) {
        data.resize(id + 1);
    }

    data[id] = v;

    for (int i = 0; i < num_tables; i++) {

        uint64_t key = hash_vector(v, i);

        tables[i][key].push_back(id);
    }
}


// Busca vecinos utilizando Multi-probe LSH.
vector<int> LSHIndex::search(
    const vector<float>& query,
    int k
) {

    if (static_cast<int>(query.size()) != dimension) {
        throw invalid_argument("Dimension de consulta incorrecta");
    }

    if (k <= 0) {
        return {};
    }

    total_candidates = 0;
    total_unique_candidates = 0;
    total_distance_calculations = 0;

    // Evita procesar repetidamente el mismo identificador.
    unordered_set<int> unique_candidates;

    // Estructura que representa una posible combinación de buckets.
    struct Probe {
        vector<int64_t> values;
        double cost;
    };

    // Consultar todas las tablas.
    for (int table_id = 0; table_id < num_tables; table_id++) {

        // Proyecciones discretizadas de la consulta.
        vector<int64_t> base =
            project_vector(query, table_id);

        // Distancia a los límites de cada bucket.
        vector<double> fractions(hashes_per_table);

        for (int j = 0; j < hashes_per_table; j++) {

            double dot_product = 0.0;

            for (int d = 0; d < dimension; d++) {
                dot_product +=
                    static_cast<double>(
                        projections[table_id][j][d]
                    ) * query[d];
            }

            double projected =
                (dot_product + offsets[table_id][j]) /
                bucket_width;

            fractions[j] = projected - floor(projected);
        }

        // Generar combinaciones de buckets vecinos.
        vector<Probe> probes;

        vector<int64_t> current(hashes_per_table);

        function<void(int, double)> generate =
            [&](int position, double cost) {

                if (position == hashes_per_table) {

                    probes.push_back({
                        current,
                        cost
                    });

                    return;
                }

                // Bucket original.
                current[position] = base[position];

                generate(position + 1, cost);

                // Bucket inferior.
                current[position] = base[position] - 1;

                generate(
                    position + 1,
                    cost + fractions[position]
                );

                // Bucket superior.
                current[position] = base[position] + 1;

                generate(
                    position + 1,
                    cost + (1.0 - fractions[position])
                );
            };

        generate(0, 0.0);

        // Priorizar las combinaciones más cercanas.
        sort(
            probes.begin(),
            probes.end(),
            [](const Probe& a, const Probe& b) {
                return a.cost < b.cost;
            }
        );

        int probes_to_check = min(
            max_probes,
            static_cast<int>(probes.size())
        );

        // Consultar los buckets seleccionados.
        for (int p = 0; p < probes_to_check; p++) {

            uint64_t key =
                combine_hash(probes[p].values);

            auto it = tables[table_id].find(key);

            if (it == tables[table_id].end()) {
                continue;
            }

            const vector<int>& bucket = it->second;

            total_candidates += bucket.size();

            for (int id : bucket) {
                unique_candidates.insert(id);
            }
        }
    }

    total_unique_candidates = unique_candidates.size();

    // Calcular distancias euclidianas al cuadrado.
    vector<pair<float, int>> distances;

    distances.reserve(unique_candidates.size());

    for (int id : unique_candidates) {

        if (
            id < 0 ||
            id >= static_cast<int>(data.size()) ||
            data[id].size() != static_cast<size_t>(dimension)
        ) {
            continue;
        }

        float distance = 0.0f;

        for (int d = 0; d < dimension; d++) {

            float diff = query[d] - data[id][d];

            distance += diff * diff;
        }

        total_distance_calculations++;

        distances.push_back({
            distance,
            id
        });
    }

    // Ordenar solamente los k mejores candidatos.
    int limit = min(
        k,
        static_cast<int>(distances.size())
    );

    if (limit == 0) {
        return {};
    }

    partial_sort(
        distances.begin(),
        distances.begin() + limit,
        distances.end(),
        [](const pair<float, int>& a, const pair<float, int>& b) {

            if (a.first != b.first) {
                return a.first < b.first;
            }

            return a.second < b.second;
        }
    );

    vector<int> result;

    result.reserve(limit);

    for (int i = 0; i < limit; i++) {
        result.push_back(distances[i].second);
    }

    return result;
}
