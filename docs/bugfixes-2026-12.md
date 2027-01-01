# Bug fixes, December 2026 to January 2027

Standard constant-population runs are not affected.

- **Founder and bottleneck growth (`pop_growth_model = 3`):** this setting was
  developed for our own founder-effect and fission experiments and isn't offered
  in the web interface. We corrected how parents are chosen during growth.
  Earlier versions kept too much genetic diversity, so diversity results from
  this setting should be rechecked.
- **Other growth models (1, 2 and 4):** the same correction. Growth model 1 also
  no longer stops early.
- **Tribal fission (experimental, still in development):** fixed the transfer of
  individuals between tribes, which people move to a new tribe (now chosen at
  random), and tribe sizes after a split. Repeated doubling needs a power-of-two
  number of tribes.
- **Tribal competition:** a tribe that dies is now refilled correctly when
  fission is on, and runs with three or more tribes no longer crash after
  saving their results.
- **Starting favorable mutations (`num_initial_fav_mutn`):** fixed a crash.
- **Minor:** fixed a possible divide by zero and some out-of-bounds reads.

Run `make test-growth` to check growth, fission and tribal competition.
