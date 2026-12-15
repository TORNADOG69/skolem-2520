# Complete guarded replay of the order-ten positivity check

December 15, 2026. Completes the finite audit begun in [draft #32](https://github.com/TORNADOG69/skolem-2520/pull/32), with the covering schedule from [#31](https://github.com/TORNADOG69/skolem-2520/pull/31). For the survey's equation (16), write X=-4+7i, Y=8+i and u_n=(2 Re(X^n)+4 Re(Y^n))²-2^n. The sequence starts 35, 574, 34,592, 8,999,992. This is a finite positivity certificate for 0≤n<9×10^18, not a result for all n or the general problem.

- Adjacent verified batches: 287.
- Base seeds, exact covered prefix starting at zero: 1,173,572.
- Guarded binary64 covering evaluations: 168,544,204,532.
- Distinct retained indices: 3,075,183.
- Close indices checked by outward-rounded 224-bit integer intervals: 61,622.
- Closest certified lower bound for |g(n)|: 1.588959886336967e-19, at n=5029155584456635671; exact lower bound = 4283827379188636257727525730998536214794342910716/2^224.
- SHA-256 of the ordered per-shard manifests: 3df4647b4940ff26e87b48aa43a0f9a00ee39471a7e4c8878ec92e5c9a603957. Each manifest's retained-hit hash and executable/input fingerprint was rechecked. An external sort verified global uniqueness.

The covering recursion is required: these are not 9 quintillion direct evaluations. Draft #32 gives the independent phase and evaluator bounds, the 47-level exact covering-slack audit, and exact integer evaluation of the first 400 terms. On the complete replay, candidates with |g_hat|<2e-14 and n>=400 were verified by integer intervals. Other retained points are separated by the uniform evaluator error. Nonretained points are excluded by the covering argument. The compiled replay used the guarded method and assumptions in #32, not the original system cosine.

## Verification assets (SHA-256)
- fast_scan_guarded.c: c55b63c747435ce9aad923d174471915b63268936e9a9e73ad7ca5e597484ac0.
- guarded: 4f2fecbe7d39983a4a6032fdde3dc2694398bd65836a5684e15e1272b36f0fe6.
- params.txt: a836ac73f665bc0fa275ad248db8fe1ea20312a821702e774bb66629437b130c.
- check_guarded_hits.py: f4d62af71254b13cfeb42ee9072021dc86c0b615d4a2cb5d05a123bd6f06b537.
- replay.py: 3077de2130e11f80ef7a213f959cfe846c7b5ef4c5af008a86ffd254dc33d023.
- verify_replay.py: 495677d1eef32ebb1c7ccebb835745d04509a3023fa3ef4ea0a18bccce2d4f64.
