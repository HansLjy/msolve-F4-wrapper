[msolve](https://msolve.lip6.fr/) is the state-of-the-art library for solving multivariable polynomial equations. At the heart of `msolve` is rational univariate representation, which relies on Groebner basis computation.

`msolve` uses the [F4](https://en.wikipedia.org/wiki/Faug%C3%A8re%27s_F4_and_F5_algorithms) algorithm to compute the Groebner basis. The actual implementation is engineering-heavy and may require parameter fine-tuning. Thus, it is desirable to separate their implementation of the F4 algorithm, which will potentially benefit more people.

This repo is a minimal example of how to use their implementation of the F4 algorithm. 

# Prerequisite

1. `msolve 0.9.4`
2. `GMP 6.3.0`
