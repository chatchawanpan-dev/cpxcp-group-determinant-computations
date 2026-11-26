# Minimum criterion for primes below ten million

For every prime `11 <= p < 10000000`, equation (1.3) holds. The checker
processed 664,575 primes, including 261,871 irregular primes, and found
zero failing profiles. Corollary 1.3 then identifies the least positive
p-divisible determinant in this range.

## Reproduce the archived output

From the repository root, with Python 3.8 or later, run

```sh
python3 minimum/reproduce.py
```

This uses the standard library and the two deposited inputs. It verifies
their SHA-256 digests, runs the checker, and compares its output byte for
byte with [the archived output](outputs/check_minimum_range.txt). A mismatch
or failed criterion produces a nonzero exit status. The [certificate](certificate.json)
gives the exact cutoff, counts, hashes of the checker and inputs, and the
command. The Git commit linked from the manuscript identifies the version.

| Input | Role |
|---|---|
| [Compressed prime table](inputs/hho_indices_p_lt_10000000_with_sentinel.txt.gz) | Original Hart–Harvey–Ong rows for every odd prime below the cutoff, followed by their first row above it |
| [Earlier census](../density_and_census/outputs/census_200000.csv) | Independent comparison of all 17,981 overlapping prime rows |

A sieve verifies the order and completeness of the prime list. For each
prime the checker halves the published Bernoulli indices, finds the first
admissible integer r, and tests every exceptional profile from t = 2
through t = 2r. For odd t = 2a+1, taking the least eligible degree over
the half-indices divisible by a tests the existence condition in (1.3).
The tests include 376,349 odd profiles. Vandiver's conjecture in this
finite range is the published result of Hart, Harvey and Ong.

## Compare with the original input

Hart, Harvey and Ong published the irregular indices with *Irregular primes
to two billion*, Math. Comp. 86 (2017), 3031–3049. The numerical data in
the compressed input are theirs. The repository's MIT license applies
to its software. [Paper](https://doi.org/10.1090/mcom/3211) · [Data listing](https://web.maths.unsw.edu.au/~davidharvey/index.php?page=research)

The upstream member is `twobillion/indices.txt` (1,620,383,972 bytes).
Its full SHA-256 is
`b1fdc10a593fe3e37ed972813f860f35a045a7732065931c040a76e92c16d2f8`.
The authors' README gives its MD5 as `1058f8add5f70c71d578c7cd87e00a7e`.
The deposited prefix ends with 9,999,991 and the sentinel 10,000,019.
The checker uses the sentinel only to establish the cutoff. The certificate
distinguishes the digest of the tested rows, the digest including the sentinel,
the gzip digest, the entire input member, and the upstream archive.

To compare the included input byte for byte against the full original
table, run the following from the repository root. This additional check
downloads 583,699,318 bytes and reads the table without extracting it to disk.

```sh
curl -fL -o twobillion.tar.bz2 https://web.maths.unsw.edu.au/~davidharvey/research/twobillion.tar.bz2
python3 minimum/reproduce.py --archive twobillion.tar.bz2
```
