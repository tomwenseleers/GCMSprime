#include <Rcpp.h>
#include <algorithm>
#include <string>

// Decode one LZF stream in a fixed-width HDF5 key chunk. A control byte
// below 32 introduces literals. Other bytes encode a length and a 13-bit
// backwards distance. A reference can overlap its own destination.
// [[Rcpp::export]]
Rcpp::RawVector icicle_lzf_cpp(Rcpp::RawVector input, int bytes) {
  if (bytes <= 0 || bytes > 14000000)
    Rcpp::stop("Invalid ICICLE key chunk size.");
  Rcpp::RawVector result(bytes);
  R_xlen_t pos = 0, out = 0, n = input.size();
  while (pos < n) {
    const unsigned tag = input[pos++];
    if (tag < 32) {
      const int count = tag + 1;
      if (count > n - pos || count > bytes - out)
        Rcpp::stop("Invalid LZF literal length.");
      std::copy_n(input.begin() + pos, count, result.begin() + out);
      pos += count;
      out += count;
    } else {
      int count = (tag >> 5);
      if (count == 7) {
        if (pos == n) Rcpp::stop("Truncated LZF length.");
        count += input[pos++];
      }
      count += 2;
      if (pos == n) Rcpp::stop("Truncated LZF distance.");
      const int back = ((tag & 31) << 8) + input[pos++] + 1;
      if (back > out || count > bytes - out)
        Rcpp::stop("Invalid LZF back reference.");
      for (int k = 0; k < count; ++k, ++out) result[out] = result[out - back];
    }
  }
  if (out != bytes) Rcpp::stop("Incomplete ICICLE key chunk.");
  return result;
}

// Materialise only the requested keys, even for a million-row chunk.
// [[Rcpp::export]]
Rcpp::CharacterVector icicle_keys_cpp(Rcpp::RawVector block, Rcpp::IntegerVector rows) {
  Rcpp::CharacterVector keys(rows.size());
  for (R_xlen_t i = 0; i < rows.size(); ++i) {
    const int row = rows[i];
    if (row < 1 || row > block.size() / 14)
      Rcpp::stop("ICICLE key position outside chunk.");
    const auto first = block.begin() + 14 * (static_cast<R_xlen_t>(row) - 1);
    keys[i] = std::string(first, first + 14);
  }
  return keys;
}
