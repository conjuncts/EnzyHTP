"""Testing the functionality implemented in enzy_htp.preparation.reactive_docking.py

Author: Galen Wei
Date: 2025-09-16
"""
import pytest

import enzy_htp.chemical as chem
from enzy_htp.structure.atom import Atom
from enzy_htp.structure.structure_constraint import DistanceConstraint
from enzy_htp.preparation.reactive_docking import deduce_distance_constraint





def create_mock_atom(element: str, x: float = 0.0, y: float = 0.0, z: float = 0.0, name: str = None) -> Atom:
    """Helper function to create a mock Atom object for testing."""
    atom_name = name if name else f"{element}1"
    return Atom.from_biopandas({
        'x_coord': x,
        'y_coord': y, 
        'z_coord': z,
        'atom_name': atom_name,
        'element_symbol': element
    })


def test_deduce_distance_constraint_h_x_bonds_known():
    """Test H-X bonds with known values from X_H_BOND_LENGTH."""
    # Test H-C bond (should be 1.07 Å)
    h_atom = create_mock_atom('H', name='H1')
    c_atom = create_mock_atom('C', name='C1')
    
    constraint = deduce_distance_constraint(h_atom, c_atom)
    assert isinstance(constraint, DistanceConstraint)
    assert constraint.target_value == pytest.approx(1.07)
    
    # Test order independence (C-H should give same result)
    constraint_reversed = deduce_distance_constraint(c_atom, h_atom)
    assert constraint_reversed.target_value == pytest.approx(1.07)

    # Test H-N bond (should be 1.0 Å)
    n_atom = create_mock_atom('N', name='N1')
    constraint_hn = deduce_distance_constraint(h_atom, n_atom)
    assert constraint_hn.target_value == pytest.approx(1.0)


def test_deduce_distance_constraint_h_x_bonds_unknown():
    """Test H-X bonds with unknown elements (should fall back to H-C value)."""
    h_atom = create_mock_atom('H', name='H1')
    o_atom = create_mock_atom('O', name='O1')  # O is not in X_H_BOND_LENGTH
    
    constraint = deduce_distance_constraint(h_atom, o_atom)
    assert isinstance(constraint, DistanceConstraint)
    # Should fallback to H-C bond length (1.07 Å)
    assert constraint.target_value == pytest.approx(1.07)


def test_deduce_distance_constraint_x_x_bonds_known():
    """Test X-X bonds with known values from X_X_BOND_LENGTH."""
    # Test C-C bond (should be 1.5 Å)
    c1_atom = create_mock_atom('C', name='C1')
    c2_atom = create_mock_atom('C', name='C2')
    
    constraint = deduce_distance_constraint(c1_atom, c2_atom)
    assert isinstance(constraint, DistanceConstraint)
    assert constraint.target_value == pytest.approx(1.5)
    
    # Test C-N bond (should be 1.5 Å)
    n_atom = create_mock_atom('N', name='N1')
    constraint_cn = deduce_distance_constraint(c1_atom, n_atom)
    assert constraint_cn.target_value == pytest.approx(1.5)
    
    # Test C-S bond (should be 1.8 Å)
    s_atom = create_mock_atom('S', name='S1')
    constraint_cs = deduce_distance_constraint(c1_atom, s_atom)
    assert constraint_cs.target_value == pytest.approx(1.8)
    
    # Test order independence
    constraint_nc = deduce_distance_constraint(n_atom, c1_atom)
    assert constraint_nc.target_value == pytest.approx(1.5)


def test_deduce_distance_constraint_x_x_bonds_unknown():
    """Test X-X bonds with unknown bond pairs (should default to 1.5 Å)."""
    # Test P-F bond (not in X_X_BOND_LENGTH)
    p_atom = create_mock_atom('P', name='P1')
    f_atom = create_mock_atom('F', name='F1')
    
    constraint = deduce_distance_constraint(p_atom, f_atom)
    assert isinstance(constraint, DistanceConstraint)
    assert constraint.target_value == pytest.approx(1.5)  # Default value
    
    # Test N-N bond (not in current X_X_BOND_LENGTH)
    n1_atom = create_mock_atom('N', name='N1')
    n2_atom = create_mock_atom('N', name='N2')
    
    constraint_nn = deduce_distance_constraint(n1_atom, n2_atom)
    assert constraint_nn.target_value == pytest.approx(1.5)  # Default value


def test_deduce_distance_constraint_constraint_properties():
    """Test that the returned constraint has correct properties."""
    h_atom = create_mock_atom('H', name='H1')
    c_atom = create_mock_atom('C', name='C1')
    
    constraint = deduce_distance_constraint(h_atom, c_atom)
    
    # Check that it's a DistanceConstraint with correct atoms
    assert isinstance(constraint, DistanceConstraint)
    assert len(constraint.atoms) == 2
    assert constraint.atoms[0] is h_atom
    assert constraint.atoms[1] is c_atom
    assert constraint.correct_num_atoms()
    assert constraint.is_distance_constraint()


def test_deduce_distance_constraint_edge_cases():
    """Test edge cases and special scenarios."""
    # Test with same atom element but different instances
    c1_atom = create_mock_atom('C', name='CA', x=0.0)
    c2_atom = create_mock_atom('C', name='CB', x=1.0)
    
    constraint = deduce_distance_constraint(c1_atom, c2_atom)
    assert constraint.target_value == pytest.approx(1.5)  # C-C bond
    
    # Test that atoms maintain their positions (constraint creation doesn't modify atoms)
    assert c1_atom.coord[0] == 0.0
    assert c2_atom.coord[0] == 1.0
