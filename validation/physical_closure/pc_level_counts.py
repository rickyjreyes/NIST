"""Number of energy levels NIST holds for every ion, from the holdings pages: python pc_level_counts.py. Writes levels/holdings.csv. No energy is read."""
import re
import subprocess
import time

from pc_lists import FS, PC, pd

URL = "https://physics.nist.gov/cgi-bin/ASD/levels_hold.pl?el="


def main():
    H = pd.read_csv(FS / "holdings.csv", keep_default_na=False)
    rows = []
    for e in dict.fromkeys(H.element):
        for t in range(4):
            r = subprocess.run(["curl", "-s", "-m", "60", URL + e], capture_output=True, text=True).stdout
            if "No. of levels" in r:
                break
            time.sleep(2 * (t + 1))
        else:
            print("failed", e)
        rows += [dict(spectrum=n.replace("%20", "_"), levels=int(c)) for n, c in re.findall(r'name="([^"]+)" OnMouseOver.*?<b>(\d+)</b></td>', r)]
        time.sleep(.15)
    pd.DataFrame(rows).to_csv(PC / "levels" / "holdings.csv", index=False)
    print(len(rows), "spectra")


if __name__ == "__main__":
    main()
