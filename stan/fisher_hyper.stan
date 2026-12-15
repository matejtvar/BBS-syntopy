functions {
  real fisher_hyper_lpmf(int k, real mu, int m1, int m2, int N) {
    if (mu <= 0) return negative_infinity();

    // Bounds for hypergeometric distribution
    int lower_bound = max({0, m1 + m2 - N});
    int upper_bound = min({m1, m2});

    // Log-numerator for the observed value k
    real log_num = lchoose(m1, k) + lchoose(N - m1, m2 - k) + k * log(mu);

    // Normalization constant calculation
    int range_size = upper_bound - lower_bound + 1;
    vector[range_size] terms;

    for (i in 0:(range_size - 1)) {
      int curr_i = lower_bound + i;
      terms[i + 1] = lchoose(m1, curr_i) + lchoose(N - m1, m2 - curr_i) + curr_i * log(mu);
    }

    return log_num - log_sum_exp(terms);
  }
}
