"""Run all exercises. Run individual exercise_N.py files for one task."""
import os
# Small tensor operations usually perform better with one BLAS thread.
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(name, "1")

import exercise_1
import exercise_2
import exercise_3
import exercise_4

if __name__ == "__main__":
    for exercise in (exercise_1, exercise_2, exercise_3, exercise_4):
        print("\nRunning", exercise.__name__, flush=True)
        exercise.main()
