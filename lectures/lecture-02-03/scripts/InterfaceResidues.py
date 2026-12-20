from pymol import cmd, stored

def interfaceResidues(cmpx, cA='c. A', cB='c. B', cutoff=1.0, selName="interface"):
    """
    interfaceResidues -- finds 'interface' residues between two chains in a complex.
    
    PARAMS
        cmpx
            The complex containing cA and cB.
        
        cA, cB
            The two chains between which interface residues will be determined.
        
        cutoff
            Minimum difference in solvent-accessible surface area (Å²)
            for residues to be considered interface residues.
        
        selName
            Name of the PyMOL selection to create.
            
    RETURNS
        - A PyMOL selection named `selName` containing interface residues.
        - A Python list of tuples: (modelName, residueNumber, dASA)
    
    AUTHOR:
        Jason Vertrees, 2009. 
        Cleaned and updated for PyMOL 2.5+ compatibility.
    """
    # Save user's current dot_solvent setting
    oldDS = cmd.get("dot_solvent")
    cmd.set("dot_solvent", 1)
    
    # Temporary object/selection names
    tempC, selName1 = "tempComplex", selName + "_tmp"
    chA, chB = "chainA_tmp", "chainB_tmp"
    
    # Duplicate the complex to avoid modifying the original
    cmd.create(tempC, cmpx)
    cmd.disable(cmpx)
    
    # Keep only the relevant chains
    cmd.remove(f"{tempC} and not (polymer and ({cA} or {cB}))")
    
    # Compute the total surface area and store it in B-factors
    cmd.get_area(tempC, load_b=1)
    cmd.alter(tempC, "q=b")
    
    # Extract individual chains and compute their areas
    cmd.extract(chA, f"{tempC} and ({cA})")
    cmd.extract(chB, f"{tempC} and ({cB})")
    cmd.get_area(chA, load_b=1)
    cmd.get_area(chB, load_b=1)
    
    # Compute ΔASA (difference in surface area)
    cmd.alter(f"{chA} or {chB}", "b=b-q")
    
    # Identify residues with ΔASA above cutoff
    stored.r = []
    cmd.iterate(f"{chA} or {chB}", "stored.r.append((model, resi, b))")
    
    cmd.enable(cmpx)
    cmd.select(selName1, "none")
    
    seen = set()
    rVal = []
    
    for (model, resi, diff) in stored.r:
        key = f"{model}_{resi}"
        if abs(diff) >= float(cutoff) and key not in seen:
            seen.add(key)
            rVal.append((model, resi, diff))
            cmd.select(selName1, f"{selName1} or ({model} and i. {resi})")
    
    # Transfer selection to main complex
    cmd.select(selName, f"{cmpx} in {selName1}")
    
    # Cleanup temporary objects
    for obj in [selName1, chA, chB, tempC]:
        cmd.delete(obj)
    
    cmd.enable(selName)
    
    # Restore original setting
    cmd.set("dot_solvent", oldDS)
    
    return rVal

cmd.extend("interfaceResidues", interfaceResidues)
