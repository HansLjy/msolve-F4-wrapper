#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <string>
#include <gmp.h>
#include <utility>
#include <vector>
#include "json/json.h"

extern "C" {

#include "msolve/msolve/msolve.h"

}

using Monomial = std::vector<int32_t>;
using Polynomial = std::vector<std::pair<Monomial, int32_t>>;

data_gens_ff_t *GetMSolveGens(const int32_t field_char,
                              const std::vector<std::string> &var_names,
                              const std::vector<Polynomial> &generators) {
  const int num_variables = var_names.size();
  auto msolve_gens = (data_gens_ff_t *)(malloc(sizeof(data_gens_ff_t)));
  msolve_gens->nvars = num_variables;
  msolve_gens->elim = 0;
  msolve_gens->ngens = generators.size();

  int total_terms = 0;
  for (const auto &poly : generators) {
    total_terms += poly.size();
  }
  msolve_gens->nterms = total_terms;
  msolve_gens->field_char = field_char;
  msolve_gens->change_var_order = -1;
  msolve_gens->linear_form_base_coef = 0;
  msolve_gens->rand_linear = 0;
  msolve_gens->random_linear_form = NULL;

  msolve_gens->vnames = (char **)(malloc(sizeof(char *) * num_variables));
  for (int i = 0; i < num_variables; i++) {
    msolve_gens->vnames[i] =
        (char *)(malloc(sizeof(char) * (var_names[i].length() + 1)));
    for (int j = 0; j < var_names[i].length(); j++) {
      msolve_gens->vnames[i][j] = var_names[i][j];
    }
    msolve_gens->vnames[i][var_names[i].length()] = '\0';
  }

  msolve_gens->lens = (int32_t *)(malloc(sizeof(int32_t) * generators.size()));
  for (size_t i = 0; i < generators.size(); i++) {
    msolve_gens->lens[i] = generators[i].size();
  }

  msolve_gens->cfs = (int32_t *)(malloc(sizeof(int32_t) * total_terms));
  msolve_gens->exps =
      (int32_t *)(calloc(total_terms * num_variables, sizeof(int32_t)));

  int pos = 0;
  for (const auto &poly : generators) {
    for (const auto &[exp, coeff] : poly) {
      msolve_gens->cfs[pos] = coeff;
      assert(exp.size() == num_variables);
      for (int i = 0; i < num_variables; i++) {
        msolve_gens->exps[pos * num_variables + i] = exp[i];
      }
      pos++;
    }
  }

  msolve_gens->mpz_cfs = NULL;

  return msolve_gens;
}

void FreeMSolveGensZp(data_gens_ff_t *msolve_gens) {
  assert(msolve_gens->random_linear_form == NULL);
  for (int i = 0; i < msolve_gens->nvars; i++) {
    free(msolve_gens->vnames[i]);
  }
  free(msolve_gens->vnames);
  free(msolve_gens->lens);
  free(msolve_gens->exps);
  free(msolve_gens->cfs);
  assert(msolve_gens->mpz_cfs == NULL);

  free(msolve_gens);
}

Polynomial GetPolynomial(int num_variables, const Json::Value& config) {
  int num_terms = config.size();

  Polynomial poly;
  for (int i = 0; i < num_terms; i++) {
    const auto &term_config = config[i];
    std::vector<int32_t> exp(num_variables);
    if (term_config.isMember("exp")) {
      const auto &exp_config = term_config["exp"];
      for (int j = 0; j < num_variables; j++) {
        exp[j] = exp_config[j].asInt();
      }
    } else {
      throw std::invalid_argument("Missing exponent");
    }

    int32_t coeff = 0;
    if (term_config.isMember("coeff")) {
      coeff = term_config["coeff"].asInt();
    }

    poly.emplace_back(exp, coeff);
  }
  return poly;
}

void ReadSystem(const std::filesystem::path &config_path, int32_t &field_char,
                std::vector<std::string> &var_names,
                std::vector<Polynomial> &generators) {
  Json::Value config;
  std::ifstream config_file(config_path);
  config_file >> config;

  int num_variables = 0;

  if (config.isMember("var-names")) {
    auto &var_names_config = config["var-names"];
    num_variables = var_names_config.size();
    for (int i = 0; i < num_variables; i++) {
      var_names.push_back(var_names_config[i].asString());
    }
  } else {
    throw std::invalid_argument("Missing variable names");
  }

  if (config.isMember("field-char")) {
    field_char = config["field-char"].asInt();
  } else {
    throw std::invalid_argument("Missing field characteristic");
  }

  if (config.isMember("generators")) {
    auto &generators_config = config["generators"];
    int num_generators = generators_config.size();
    for (int i = 0; i < num_generators; i++) {
      generators.push_back(GetPolynomial(num_variables, generators_config[i]));
    }
  } else {
    throw std::invalid_argument("Missing field generators");
  }
}

int32_t ParseCoeff(int32_t ff_bits, const bs_t *const bs, hm_t coeff_array_idx, len_t idx) {
  switch (ff_bits) {
  case 8:
    return bs->cf_8[coeff_array_idx][idx];
  case 16:
    return bs->cf_16[coeff_array_idx][idx];
  default:
    return bs->cf_32[coeff_array_idx][idx];
  }
}

void ParseMSolveGroebnerBasis(const data_gens_ff_t *gens, const bs_t *const bs,
                              md_t *md,
                              std::vector<Polynomial> &groebner_basis) {
  // Our assumption: GRevLex order, no elimination block.
  int num_variables = gens->nvars;

  for (int i = 0; i < bs->lml; i++) {
    // lml is the number of leading monomials = number of basis since reduced.

    // bs_t stores the monomials and coefficients together.
    // The real data is stored in bs_t.ht and bs_t stores the index

    // bs->lmps[i] is the index for the i-th polynomial, denoted by idx.
    //     It can be used to access the hash table for further info.
    // bs->hm[idx] stores all the monomials, with meta-data
    // bs->hm[idx][LENGTH] is the number of monomials
    // bs->hm[idx][COEFFS] is the index (denoted by coeff_array_idx) to the
    //     coefficients array. The coefficients for the i-th term can be
    //     accessed by bs->cf_XX[coeff_array_idx][i].
    // bs->hm[idx][OFFSET + i] is the index (denoted by exponents_idx) to
    //     the exponents of the i-th term. The exponent for x_j (j starts
    //     at 0) can be accessed by bs->ht->ev[exponents_idx][j + 1]. (+1
    //     because ev also stores total degree)

    auto polynomial_idx = bs->lmps[i];
    if (bs->hm[polynomial_idx] == NULL) {
      groebner_basis.emplace_back(); // The zero polynomial
    } else {
      Polynomial polynomial;

      auto num_terms = bs->hm[polynomial_idx][LENGTH];
      auto coeff_array_idx = bs->hm[polynomial_idx][COEFFS];

      for (int i = 0; i < num_terms; i++) {
        int32_t coeff = ParseCoeff(md->ff_bits, bs, coeff_array_idx, i);

        auto exponents_idx = bs->hm[polynomial_idx][OFFSET + i];
        Monomial monomial(num_variables);
        for (int j = 0; j < num_variables; j++) {
          monomial[j] = bs->ht->ev[exponents_idx][j + 1];
        }
        polynomial.emplace_back(monomial, coeff);
      }

      groebner_basis.push_back(polynomial);
    }
  }
}


int main() {
  data_gens_ff_t* gens = NULL;
  {
    int32_t field_char = -1;
    std::vector<std::string> var_names;
    std::vector<Polynomial> generators;

    ReadSystem(std::filesystem::path(EXAMPLE_DIR) / "cyclic5-16.json",
               field_char, var_names, generators);
    gens = GetMSolveGens(field_char, var_names, generators);
  }

  char output_file [] = "/home/hans/Program/Test/msolve-test/examples/cyclic5-16.res";

  int32_t ht_size;
  int32_t nr_threads;
  int32_t max_nr_pairs;
  int32_t elim_block_len;
  int32_t reset_ht;
  int32_t la_option;
  int32_t use_signatures;
  int32_t info_level;
  int32_t pbm_file;

  printf("nvars = %d\n", gens->nvars);
  printf("elim = %d\n", gens->elim);
  printf("ngens = %d\n", gens->ngens);
  printf("nterms = %d\n", gens->nterms);
  printf("field_char = %d\n", gens->field_char);
  printf("change_var_order = %d\n", gens->change_var_order);
  printf("linear_form_base_coef = %d\n", gens->linear_form_base_coef);
  printf("rand_linear = %d\n", gens->rand_linear);

  const int32_t *lens = gens->lens;
  const int32_t *exps = gens->exps;
  uint32_t field_char = gens->field_char;
  const void *cfs = gens->mpz_cfs;
  if (gens->field_char) {
    cfs = gens->cfs;
  } else {
    cfs = gens->mpz_cfs;
  }
  int mon_order = 0;
  int32_t nr_vars = gens->nvars;
  int32_t nr_gens = gens->ngens;
  int reduce_gb = 1;
  int32_t nr_nf = 0;

  /* initialize stuff */
  md_t *st = allocate_meta_data();

  int truncate_lifting = 0;
  int *invalid_gens = NULL;
  int res = validate_input_data(
    &invalid_gens, cfs, lens, &field_char, &mon_order, &elim_block_len,
    &nr_vars, &nr_gens, &nr_nf, &ht_size, &nr_threads, &max_nr_pairs,
    &reset_ht, &la_option, &use_signatures, &reduce_gb, &truncate_lifting,
    &info_level);

  const uint32_t prime_start = (uint32_t)(1) << 30;
  const int32_t nr_primes = nr_threads;

  /* all data is corrupt */
  if (res == -1) {
    fprintf(stderr, "Invalid input generators, msolve now terminates.\n");
    free(st);
    free(invalid_gens);
    exit(-1);
  }
  /* checks and set all meta data. if a nonzero value is returned then
   * some of the input data is corrupted. */

  if (check_and_set_meta_data_trace(
        st, lens, exps, cfs, invalid_gens, field_char, mon_order,
        elim_block_len, nr_vars, nr_gens, nr_nf, ht_size, nr_threads,
        max_nr_pairs, reset_ht, la_option, use_signatures, reduce_gb,
        prime_start, nr_primes, pbm_file, 0 /*truncate_lifting */,
        info_level)) {
    free(st);
    exit(-1);
  }

  /* lucky primes */
  primes_t *lp = (primes_t *)calloc(st->nthrds, sizeof(primes_t));

  bs_t *bs_qq = initialize_basis(st, NULL);

  /* read in ideal, move coefficients to integers */
  import_input_data(bs_qq, st, 0, st->ngens_input, lens, exps, cfs,
                    invalid_gens);
  //free(invalid_gens);
  invalid_gens = NULL;

  print_initial_statistics(stdout, st);

  /* for faster divisibility checks, needs to be done after we have
   * read some input data for applying heuristics */
  calculate_divmask(bs_qq->ht);

  /* sort initial elements, smallest lead term first */
  sort_r(bs_qq->hm, (unsigned long)bs_qq->ld, sizeof(hm_t *), initial_input_cmp,
         bs_qq->ht);
  if (gens->field_char == 0) {
    remove_content_of_initial_basis(bs_qq);
    /* generate lucky prime numbers */
    generate_lucky_primes(lp, bs_qq, st->prime_start, st->nthrds);
  } else {
    lp->old = 0;
    lp->ld = 1;
    lp->p = (uint32_t*) calloc(1, sizeof(uint32_t));
    normalize_initial_basis(bs_qq, st->fc);
  }

  int32_t err = 0;
  core_gba(bs_qq, st, &err, gens->field_char);

  if (err) {
    exit(-1);
  }
  st->print_gb = 2;

  std::vector<Polynomial> groebner_basis;
  ParseMSolveGroebnerBasis(gens, bs_qq, st, groebner_basis);

  for (const auto &polynomial : groebner_basis) {
    for (const auto &[monomial, coeff] : polynomial) {
      std::cout << " + (" << coeff << ") ";
      for (int i = 0; i < gens->nvars; i++) {
        if (monomial[i] > 0) {
          std::cout << gens->vnames[i];
          if (monomial[i] > 1) {
            std::cout << "^" << monomial[i];
          }
        }
      }
    }
    std::cout << std::endl;
  }
}
