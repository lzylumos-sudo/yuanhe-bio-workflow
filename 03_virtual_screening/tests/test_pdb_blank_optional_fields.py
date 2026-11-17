"""PDB blank optional numeric fields must follow the existing missing-field defaults."""
import pytest
from zvss.util import parse_pdb_text

def record(occupancy="      ",bfactor="      "):
    return "ATOM      1  CA  GLY A   1      10.000  20.000  30.000"+occupancy+bfactor+"           C  "

def test_blank_fields_keep_coordinates_and_existing_default_policy():
    atom=parse_pdb_text(record()).atoms[0]
    assert (atom.x,atom.y,atom.z)==(10,20,30)
    assert atom.occupancy==1 and atom.bfactor==0

def test_explicit_zero_and_numeric_fields_are_preserved():
    atom=parse_pdb_text(record("  0.00"," 12.50")).atoms[0]
    assert atom.occupancy==0 and atom.bfactor==12.5

@pytest.mark.parametrize("occupancy,bfactor",[("  nope","  0.00"),("  1.00","  nope")])
def test_malformed_numeric_fields_still_fail(occupancy,bfactor):
    with pytest.raises(ValueError):parse_pdb_text(record(occupancy,bfactor))
