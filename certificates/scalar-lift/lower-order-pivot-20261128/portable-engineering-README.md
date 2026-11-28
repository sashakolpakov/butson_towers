# Low-order engineering packet

See RESULTS.md for measured outcomes and exact scope. No new Hadamard
order was obtained. Historical primary inputs and original scripts remain
unchanged; portable_*.py files change paths/output names only.

Verify manifest.json before replay. Rebuild the two native backends:

```sh
c++ -O3 -std=c++17 identity/experiments/scalar_lift/williamson_identity_quotient.cpp -o identity-engine
./identity-engine --self-test-generators /tmp/direct-generator-replay.json
./identity-engine identity/input-13.txt /tmp/direct-W13-fresh 10 0 0 fresh-control
c++ -O3 -std=c++17 mitm/q6_mitm_cd.cpp -o mitm-engine
./mitm-engine mitm/pools /tmp/expanded-CD-fresh 60 0
```

Run the independent Python controls with NumPy available:

```sh
python mitm/portable_test.py
python mitm/portable_literal_replay.py
python paired/portable_pairing_probe.py
python paired/portable_gs_all_involution_profiles.py
python paired/portable_check_mixed_GS_factorization.py
```

The larger paired structured scan is also retained as
paired/portable_structured_pairing_probe.py. These fixed-family exclusions
do not classify arbitrary pairings or all sources at the target orders.

The MITM input is little-endian raw 88-byte A/B and 100-byte C/D data; its
backend refuses a big-endian host. A completed nonzero-start suffix remains
separate from a full finite-pool proof. All matches, if any, still require
independent full literal core/corner/Gram verification.
