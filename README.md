# crack128-d15pm

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/fengzhengshi-max/crack128-d15pm/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/fengzhengshi-max/crack128-d15pm/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fast pure-Python prime factorization of up to 128 integers below 2^62.
When a batch has at least 24 distinct values, Bernstein-style batch
trial division (a product/remainder tree over the batch) finds every
prime factor up to 20000 for all numbers at once in a few milliseconds;
smaller batches trial-divide by the primes up to 1000.  Remaining
cofactors are split with Brent's variant of Pollard's rho (batch gcd
every 64 steps, inner loop unrolled by 8, batch product reset per
batch so multi-factor numbers do not force retries), with a perfect
square shortcut for prime squares.  Primality is deterministic
Miller-Rabin for n < 2^64 using the known seven-base set, so strong
pseudoprimes to small bases are still factored correctly.  Duplicate
inputs are factored once and cached.  The program reads the sole
`/input/<id>.in` file and writes `/output/<id>.out`; with no `/input`
it reads stdin and writes stdout, which is how the public sample is
checked locally.  All four public kit examples match their reference
outputs, and the factorizer was verified against naive trial division
on thousands of small values plus Carmichael numbers, strong
pseudoprimes, prime powers, and the largest values in range.

## Run it

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=cgq1ed20&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
