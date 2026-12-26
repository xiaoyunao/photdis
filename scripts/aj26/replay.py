"""Reproduce all original review and paired columns in an isolated directory."""

from selection import old, pd, D
import review
import shutil

review.O = D / "replay"
review.O.mkdir(exist_ok=True)
shutil.copyfile(old / "lock.json", review.O / "lock.json")
review.review()
for name in ["review.csv", "paired.csv"]:
    a = pd.read_csv(old / name)
    pd.testing.assert_frame_equal(
        a, pd.read_csv(review.O / name), rtol=1e-11, atol=1e-12
    )
    print(
        name,
        a.shape,
        "pass",
        (old / name).read_bytes() == (review.O / name).read_bytes(),
    )
