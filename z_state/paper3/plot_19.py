"""Plot archived bounds from study 19. Run with Python and matplotlib."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
rows = [line.split() for line in (here / '19-phase/location.txt').read_text().splitlines()
        if line.startswith('location 128 0 0 ')]
fig, ax = plt.subplots(figsize=(7, 3.8), layout='constrained')
for deg, color in [('10', '#007769'), ('20', '#b64419')]:
    data = sorted((float(r[4]), 100*float(r[-1])) for r in rows if r[5] == deg)
    assert [x for x, _ in data] == [0, 1, 2, 3]
    ax.plot(*zip(*data), 'o-', label=f'Phase error ≤ {deg}°', color=color)
ax.axhline(5, color='#344b65', linestyle='--', label='5% target')
ax.set(xticks=range(4), xlabel='Frequency error bound (Hz)', ylabel='Miss probability bound (%)',
       title='Three channels, 48 ms, 5% false alarm limit')
ax.legend(frameon=False)
ax.grid(alpha=.2)
fig.savefig(here / 'phase_19.png', dpi=155)
