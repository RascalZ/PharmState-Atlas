"""Update color/mark references in the reviewed English legends for this figure set."""
from pathlib import Path

OUT=Path(__file__).resolve().parents[2]
OLD=OUT.parent/'utrecht_figure_review_20261130'
text=(OLD/'Figure_legends.md').read_text('utf8')
edits=[
    ('The blue branch follows','The upper, jade-tinted row follows'),
    ('The orange branch follows','The lower, plum-tinted row follows'),
    ('Circles and open squares represent UCell and Beyondcell, respectively.',
     'Blue circles represent UCell and terracotta squares represent Beyondcell.'),
    ('**B** compares signature sources at a fixed method.',
     'In A, deeper plum indicates a higher median on a 0–1 scale. **B** compares signature sources at a fixed method.'),
    ('Whiskers show exact binomial 95% Monte Carlo intervals.',
     'The filled gold circle denotes matching on expression and detection. The open gold square denotes additional matching on correlation with cell-cycle expression. Whiskers show exact binomial 95% Monte Carlo intervals.'),
    ('Each point represents one within-study donor position.','Each point represents one within-study donor position. Plum squares mark negative contrasts in A and C.'),
    ('Donor-specific detection matching is shown in S15.',
     'Gold circles represent individual control sets, and jade diamonds represent the observed irinotecan signature. Donor-specific detection matching is shown in S15.'),
    ('P19a and P19b were held out together',
     'Open gray circles show the cell-cycle-only model and filled jade squares show the model including the signature. P19a and P19b were held out together'),
    ('The mesenchymal-like, hypoxia and apoptosis programs contained',
     'Filled and open symbols denote high- and low-score groups, respectively. Blue circles indicate UCell and terracotta squares indicate Beyondcell. The mesenchymal-like, hypoxia and apoptosis programs contained'),
    ('The estimated contrast was smaller in 7 after additional adjustment for cell cycle.',
     'The estimated contrast was smaller in 7 after additional adjustment for cell cycle. Open gray circles mark the RNA depth model, and jade diamonds mark the model with additional cell-cycle adjustment.'),
    ('Gray circles show observed high-minus-low prevalence, blue triangles the linear M2 coefficient and orange squares the standardized logistic-model contrast, all in percentage points.',
     'Jade diamonds show observed high-minus-low prevalence, gray triangles show the linear M2 coefficient and plum squares show the standardized logistic-model contrast. All three estimates are in percentage points.'),
    ('The two symbols compare adjustment for RNA depth alone and for depth plus cell cycle in the same cells or nuclei.',
     'Open gray circles show adjustment for RNA depth alone, and filled jade diamonds show adjustment for depth plus cell cycle in the same cells or nuclei.'),
    ('The smallest observed NES was 1.3663',
     'Deeper plum indicates a larger positive NES. A jade outline marks the smallest observed NES. This value was 1.3663'),
    ('At the unrounded observed minimum, the two matching schemes gave 4/199 and 78/199 pairs, respectively.',
     'The solid gold curve shows expression and detection matching. The dashed dark-gold curve includes additional matching on correlation with cell-cycle expression. At the unrounded observed minimum, the two matching schemes gave 4/199 and 78/199 pairs, respectively.'),
    ('Segments connect paired tissues.',
     'Blue circles show UCell and terracotta squares show Beyondcell. Open markers indicate adjacent-normal organoids and filled markers indicate tumor organoids. Segments connect paired tissues.'),
]
for src,dest in edits:
    assert text.count(src)==1,src
    text=text.replace(src,dest)
(OUT/'Figure_legends.md').write_text(text,'utf8')

