#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <json/value.h>
#include <stdexcept>
#include <string>
#include <gmp.h>
#include <utility>
#include <vector>
#include "json/json.h"

extern "C" {

#include "msolve/msolve/msolve.h"

}


namespace msolve {

static inline void display_monomial(FILE *file, data_gens_ff_t *gens, int64_t pos,
                                    int32_t **bexp){
  int32_t exp = 0;
  for(int k = 0; k < gens->nvars - gens->elim; k++){
    exp = (*bexp)[(pos)*(gens->nvars - gens->elim) + k];
    if(exp > 0){
      break;
    }
  }
  if(exp == 0){
    fprintf(file, "1");
    return;
  }
  for(int k = 0; k < (gens->nvars - gens->elim); k++){
    exp = (*bexp)[(pos)*(gens->nvars - gens->elim) + k];
    if(exp > 0){
      fprintf(file, "*");
      if(exp==1){
        fprintf(file, "%s", gens->vnames[k + gens->elim]);
      }
      else{
        fprintf(file, "%s^%d",gens->vnames[k + gens->elim], exp);
      }
    }
  }
}

static inline int32_t display_monomial_single(FILE *file, data_gens_ff_t *gens,
                                              int64_t pos, int32_t **bexp){
  int32_t exp = 0;
  int32_t b = 0;
  for(int k = 0; k < gens->nvars - gens->elim; k++){
    exp = (*bexp)[(pos)*(gens->nvars - gens->elim) + k];
    if(exp > 0){
      break;
    }
  }
  if(exp == 0){
    fprintf(file, "1");
    return 0;
  }
  for(int k = 0; k < gens->nvars - gens->elim; k++){
    exp = (*bexp)[(pos)*(gens->nvars - gens->elim) + k];
    if(exp > 0){
      if(exp==1){
        if(b){
          fprintf(file, "*%s", gens->vnames[k + gens->elim]);
        }
        else{
          fprintf(file, "%s", gens->vnames[k + gens->elim]);
        }
      }
      else{
        if(b){
          fprintf(file, "*%s^%d",gens->vnames[k + gens->elim], exp);
        }
        else{
          fprintf(file, "%s^%d",gens->vnames[k + gens->elim], exp);
        }
      }
      b = 1;
    }
  }
  return b;
}


static inline int32_t display_monomial_full(FILE *file, const int nv,
                                            char **vnames,
                                            int64_t pos, int32_t *bexp){
  int32_t exp, b = 0;
  for(int k = 0; k < nv; k++){
    exp = (bexp)[(pos)*nv + k];
    if(exp > 0){
      if(exp==1){
        if(b){
          //          fprintf(file, "*%s", vnames[k]);
          fprintf(file, "*x%d", k+1);
        }
        else{
          //          fprintf(file, "%s", vnames[k]);
          fprintf(file, "x%d", k+1);
        }
      }
      else{
        if(b){
          fprintf(file, "*x%d^%d",k+1, exp);
        }
        else{
          fprintf(file, "x%d^%d",k+1, exp);
        }
      }
      b = 1;
    }
  }
  if(b==0){
    fprintf(file, "1");
  }
  return b;
}

static void print_msolve_polynomials_ff(
  FILE *file,
  const bi_t from,
  const bi_t to,
  const bs_t * const bs,
  const ht_t * const ht,
  const md_t *st,
  char **vnames,
  const int lead_ideal_only,
  const int is_nf
  )
{
  len_t i, j, k, idx;

  len_t len   = 0;
  hm_t *hm    = NULL;

  const len_t nv  = ht->nv;
  const len_t ebl = ht->ebl;
  const len_t evl = ht->evl;

  /* state context if full basis is printed */
  if (is_nf == 0 && from == 0 && to == bs->lml) {
    if (lead_ideal_only != 0) {
      fprintf(file, "#Leading ideal data\n");
    } else {
      fprintf(file, "#Reduced Groebner basis data\n");
    }
    fprintf(file, "#---\n");
    fprintf(file, "#field characteristic: %u\n", st->gfc);
    fprintf(file, "#variable order:       ");
    for (i = 0; i < nv-1; ++i) {
      fprintf(file, "%s, ", vnames[i]);
    }
    fprintf(file, "%s\n", vnames[nv-1]);
    if (st->nev == 0) {
      fprintf(file, "#monomial order:       graded reverse lexicographical\n");
    } else {
      if (st->nev == 1) {
        fprintf(file, "#monomial order:       eliminating first variable, blocks: graded reverse lexicographical\n");
      } else {
        fprintf(file, "#monomial order:       eliminating first %d variables, blocks: graded reverse lexicographical\n", st->nev);
      }
    }
    if (bs->lml == 1) {
      fprintf(file, "#length of basis:      1 element\n");
    } else {
      fprintf(file, "#length of basis:      %u elements sorted by increasing leading monomials\n", bs->lml);
    }
    fprintf(file, "#---\n");
  }

  int *evi    =   (int *)malloc((unsigned long)ht->nv * sizeof(int));
  if (ebl == 0) {
    for (i = 1; i < evl; ++i) {
      evi[i-1]    =   i;
    }
  } else {
    for (i = 1; i < ebl; ++i) {
      evi[i-1]    =   i;
    }
    for (i = ebl+1; i < evl; ++i) {
      evi[i-2]    =   i;
    }
  }

  if (lead_ideal_only != 0) {
    int ctr = 0;
    fprintf(file, "[");
    for (i = from; i < to; ++i) {
      idx = bs->lmps[i];
      if (bs->hm[idx] == NULL) {
        fprintf(file, "0,\n");
      } else {
        hm  = bs->hm[idx]+OFFSET;
        len = bs->hm[idx][LENGTH];
        ctr = 0;
        k = 0;
        while (ctr == 0 && k < nv) {
          if (ht->ev[hm[0]][evi[k]] > 0) {
            fprintf(file, "%s^%u",vnames[k], ht->ev[hm[0]][evi[k]]);
            ctr++;
          }
          k++;
        }
        for (;k < nv; ++k) {
          if (ht->ev[hm[0]][evi[k]] > 0) {
            fprintf(file, "*%s^%u",vnames[k], ht->ev[hm[0]][evi[k]]);
            ctr++;
          }
        }
        if (ctr == 0) {
          fprintf(file, "1");
        }
        if (i < to-1) {
          fprintf(file, ",\n");
        } else {
          fprintf(file, "]:\n");
        }
      }
    }
  } else {
    fprintf(file, "[");
    for (i = from; i < to; ++i) {
      idx = bs->lmps[i];
      if (bs->hm[idx] == NULL) {
        fprintf(file, "0");
      } else {
        hm  = bs->hm[idx]+OFFSET;
        len = bs->hm[idx][LENGTH];
        switch (st->ff_bits) {
        case 0 :
          fprintf(file, "%u", bs->cf_32[bs->hm[idx][COEFFS]][0]);
          break;
        case 8:
          fprintf(file, "%u", bs->cf_8[bs->hm[idx][COEFFS]][0]);
          break;
        case 16:
          fprintf(file, "%u", bs->cf_16[bs->hm[idx][COEFFS]][0]);
          break;
        case 32:
          fprintf(file, "%u", bs->cf_32[bs->hm[idx][COEFFS]][0]);
          break;
        }
        for (k = 0; k < nv; ++k) {
          if (ht->ev[hm[0]][evi[k]] > 0) {
            fprintf(file, "*%s^%u",vnames[k], ht->ev[hm[0]][evi[k]]);
          }
        }
        for (j = 1; j < len; ++j) {
          switch (st->ff_bits) {
          case 0:
            fprintf(file, "+%u", bs->cf_32[bs->hm[idx][COEFFS]][j]);
            break;
          case 8:
            fprintf(file, "+%u", bs->cf_8[bs->hm[idx][COEFFS]][j]);
            break;
          case 16:
            fprintf(file, "+%u", bs->cf_16[bs->hm[idx][COEFFS]][j]);
            break;
          case 32:
            fprintf(file, "+%u", bs->cf_32[bs->hm[idx][COEFFS]][j]);
            break;
          }
          for (k = 0; k < nv; ++k) {
            if (ht->ev[hm[j]][evi[k]] > 0) {
              fprintf(file, "*%s^%u",vnames[k], ht->ev[hm[j]][evi[k]]);
            }
          }
        }
	    }
	    if (i < to-1) {
	      fprintf(file, ",\n");
	    } else {
	      fprintf(file, "]:\n");
	    }
    }
  }
  free(evi);
}

static void print_ff_nf_data(
  const char *fn,
  const char *mode,
  const bi_t from,
  const bi_t to,
  const bs_t *bs,
  const ht_t *ht,
  const md_t *st,
  const data_gens_ff_t *gens,
  const int32_t print_gb)
{
  if (print_gb > 0) {
    if(fn != NULL){
      FILE *ofile = fopen(fn, mode);
      print_msolve_polynomials_ff(ofile, from, to, bs, ht,
                                  st, gens->vnames, 2-print_gb, 1);
      fclose(ofile);
    }
    else{
      print_msolve_polynomials_ff(stdout, from, to, bs, ht,
                                  st, gens->vnames, 2-print_gb, 1);
    }
  }
}

static void print_ff_basis_data(
  const char *fn,
  const char *mode,
  const bs_t *bs,
  const ht_t *ht,
  const md_t *st,
  const data_gens_ff_t *gens,
  const int32_t print_gb)
{
  if (print_gb > 0) {
    if(fn != NULL){
      FILE *ofile = fopen(fn, mode);
      print_msolve_polynomials_ff(ofile, 0, bs->lml, bs, ht,
                                  st, gens->vnames, 2-print_gb, 0);
      fclose(ofile);
    }
    else{
      print_msolve_polynomials_ff(stdout, 0, bs->lml, bs, ht,
                                  st, gens->vnames, 2-print_gb, 0);
    }
  }
}


static void beginning_strterm_to_mpz(char *str, mpz_t *num, mpz_t *den){
  /* fprintf(stderr, "TERM = %s\n", str); */
  mpq_t tmp;
  mpq_init(tmp);
  mpz_set_ui(*num, 1);
  mpz_set_ui(*den, 1);
  size_t m = 0;
  size_t len = strlen(str);
  for(m = 0; m < len; m++){
    if(str[m]=='*' || str[m]==',') break;
  }
  const size_t sz = m;
  char *buf = (char *)malloc((sz+1) * sizeof(char));
  for(long i = 0; i < sz; i++){
    buf[i]=str[i];
  }
  buf[sz]='\0';

  int b = mpq_set_str(tmp, buf, 10);
  mpq_get_num(*num, tmp);
  mpq_get_den(*den, tmp);
  if(b!=0) {
    if (buf[0] == '-') {
      mpz_set_si(*num, -1);
      mpz_set_si(*den, 1);
    } else {
      mpz_set_si(*num, 1);
      mpz_set_si(*den, 1);
    }
  }
  free(buf);
  mpq_clear(tmp);
}

static void inner_strterm_to_mpz(char *str, mpz_t *num, mpz_t *den){
  mpq_t tmp;
  mpq_init(tmp);
  mpz_set_ui(*num, 1);
  mpz_set_ui(*den, 1);
  size_t m = 0;
  size_t len = strlen(str);
  for(m = 0; m < len; m++){
    if(str[m]=='*' || str[m]==',') break;
  }
  const size_t sz = m;
  char *buf = (char *)malloc((sz+1) * sizeof(char));
  for(long i = 1; i < sz; i++){
    buf[i-1]=str[i];
  }
  buf[sz-1]='\0';

  int b = mpq_set_str(tmp, buf, 10);
  mpq_get_num(*num, tmp);
  mpq_get_den(*den, tmp);
  if(b!=0) {
    mpz_set_si(*num, 1);
    mpz_set_si(*den, 1);
  }
  if(str[0]=='-'){
    mpz_neg(*num, *num);
  }
  free(buf);
  mpq_clear(tmp);
}

static inline void display_gens_ff(FILE *fh, data_gens_ff_t *gens){
  int64_t pos = 0;
  int32_t c;
  for(long i = 0; i < gens->ngens; i++){
    for(long j = 0; j < gens->lens[i]-1; j++){
      c = gens->cfs[pos+j];
      if(c != 1){
        fprintf(fh, "%d", c);
        display_monomial(fh, gens, pos+j, &gens->exps);
      }
      else{
        display_monomial_single(fh, gens, pos+j, &gens->exps);
      }
      fprintf(fh, "+");
    }
    c = gens->cfs[pos+gens->lens[i]-1];
    if(c!= 1){
      fprintf(fh, "%d*", c);
      display_monomial(fh, gens, pos+gens->lens[i]-1, &gens->exps);
    }
    else{
      int b = display_monomial_single(fh, gens, pos+gens->lens[i]-1, &gens->exps);
      if(b==0){
        fprintf(fh, "1");
      }
    }
    pos+=gens->lens[i];
    if(i < gens->ngens-1){
      fprintf(fh,",\n");
    }
    else{
      fprintf(fh,"\n");
    }
  }
}

static void display_gens_mpz(FILE *fh, data_gens_ff_t *gens){
  long pos = 0, posex = 0;
  for(long i = 0; i < gens->ngens; i++){
    for(long j = 0; j < gens->lens[i]-1; j++){
      if(mpz_cmp_ui(*(gens->mpz_cfs[pos+2*j]), 1) != 0){
        mpz_out_str(fh, 10, *(gens->mpz_cfs[pos+2*j]));
        display_monomial(fh, gens, posex+j, &gens->exps);
      }
      else{
        display_monomial_single(fh, gens, posex+j, &gens->exps);
      }
      if(mpz_cmp_ui(*(gens->mpz_cfs[pos+2*(j+1)]), 0) > 0){
        fprintf(fh, "+");
      }
    }
    if(mpz_cmp_ui(*(gens->mpz_cfs[pos+ 2*(gens->lens[i] -1)]), 1) != 0){
      mpz_out_str(fh, 10, *(gens->mpz_cfs[pos+2*(gens->lens[i]-1)]));
      display_monomial(fh, gens, posex+(gens->lens[i]-1), &gens->exps);
    }
    else{
      int b = display_monomial_single(fh, gens, posex+gens->lens[i]-1, &gens->exps);
      if(b==0){
        fprintf(fh, "1");
      }
    }
    pos+=2*gens->lens[i];
    posex+=gens->lens[i];
    if(i < gens->ngens-1){
      fprintf(fh,",\n");
    }
    else{
      fprintf(fh,"\n");
    }
  }
}

static inline void display_gens(FILE *fh, data_gens_ff_t *gens){
  for(int i = 0; i < gens->nvars-1; i++){
    fprintf(fh, "%s, ", gens->vnames[i]);
  }
  fprintf(fh, "%s\n", gens->vnames[gens->nvars-1]);
  fprintf(fh, "%d\n", gens->field_char);
  if(gens->field_char > 0){
    display_gens_ff(fh, gens);
  }
  else{
    display_gens_mpz(fh, gens);
  }
}

}

namespace msolve_internal {

inline void print_groebner_basis(const data_gens_ff_t *gens,
                                 const bs_t *const bs, md_t *md,
                                 const int32_t fc) {
  if (md->print_gb) {
    int32_t gfc = md->gfc;
    md->gfc = fc;
    msolve::print_ff_basis_data(NULL, "w", bs, bs->ht, md, gens,
                                md->print_gb);

    md->gfc = gfc;
  }
}


} // namespace msolve_internal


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

  msolve_internal::print_groebner_basis(gens, bs_qq, st, gens->field_char);
}
