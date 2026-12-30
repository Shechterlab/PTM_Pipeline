"""classify_clinvar(): word parts that name another organ or gene do not decide the family (scripts/disease_families.py)."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from disease_families import classify_clinvar  # noqa: E402

CANCER, KIDNEY, CONGENITAL, EYE = ('Cancer / neoplasia', 'Kidney, urinary and reproductive', 'Developmental / congenital syndromes', 'Eye and ear')


@pytest.mark.parametrize('name,family', [
    # a tumor of the kidney or the adrenal gland is a cancer
    ('Nonpapillary renal cell carcinoma', CANCER), ('Hereditary leiomyomatosis and renal cell cancer', CANCER), ('Clear cell carcinoma of kidney', CANCER),
    ('Inherited renal cancer', CANCER), ('Adrenal cortex carcinoma', CANCER), ('Adrenal cortex neoplasm', CANCER),
    ('Aldosterone-producing adrenal adenoma, somatic', CANCER),
    # "adrenal" is not "renal"
    ('Congenital adrenal hyperplasia', CONGENITAL), ('Congenital adrenal hypoplasia, X-linked', CONGENITAL), ('Congenital Adrenal Insufficiency', CONGENITAL),
    # "secreting" and "dystransthyretinemic" are not "retin"; UBAP1L is not BAP1
    ('PITUITARY ADENOMA 6, ACTH-SECRETING, SOMATIC', CANCER), ('Hyperthyroxinemia, dystransthyretinemic', 'Other / unassigned'),
    ('UBAP1L-related disorder', 'Other / unassigned'),
    # unchanged
    ('BAP1-related tumor predisposition syndrome', CANCER), ('Retinoblastoma', CANCER), ('Retinitis pigmentosa', EYE), ('Retinal dystrophy', EYE),
    ('Polycystic kidney disease', KIDNEY), ('Renal tubular acidosis', KIDNEY), ('Nephronophthisis', KIDNEY),
])
def test_family(name, family):
    assert classify_clinvar(name)[0] == family
