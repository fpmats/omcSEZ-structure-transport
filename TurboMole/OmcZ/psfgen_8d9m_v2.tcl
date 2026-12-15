set version v2
#crystal structure
set pdbid 8d9m
set pdb ${pdbid}_merge.pdb 
#same crystal structure but with segment name
set pdbname ${pdbid}_${version}.pdb 
#molecule specific parameter file and general charm parameter file
set topologyfile {../214_2013_1370_MOESM3_ESM.inp /pub/jfreites/c36/toppar/top_all36_prot.rtf}
#load the pdb file
set mol1 [mol new $pdb] 
#list for chain/segment that needed
set seglist {A B C D E F G}
#loop through seglist, and assign them with new chain name
foreach segid $seglist {
	set sel [atomselect top "chain $segid"]
	$sel set segname $segid
        #find each hemC
	set hemfe [atomselect top "chain $segid and element Fe"]
        set hemlist [$hemfe get resid]
        set cys34list {}
        set cys34seglist {}
        set cys37list {}
        set cys37seglist {}
        #loop through hemC and change resname to CYC or CYD, in accordance to topology file 
	foreach hemid $hemlist {
                set cys34 [atomselect top "element S and within 3 of {name CAB and chain $segid and resid $hemid}"]
		lappend cys34list [$cys34 get resid]
                lappend cys34seglist [$cys34 get segname]
                set cys37 [atomselect top "element S and within 3 of {name CAC and chain $segid and resid $hemid}"]
                lappend cys37list [$cys37 get resid]
                lappend cys37seglist [$cys37 get segname]
        }
	foreach cys34id $cys34list cys34segid $cys34seglist cys37id $cys37list cys37segid $cys37seglist hemid $hemlist {
		set selcys34 [atomselect top "segname $cys34segid and resid $cys34id"]
		$selcys34 set resname CYC
		set selcys37 [atomselect top "segname $cys37segid and resid $cys37id"]
		$selcys37 set resname CYD
	}        
	$sel writepdb ${pdbid}_${segid}_${version}.pdb
}
#rewrite pdb in $pdbname for the whole thing
set sel [atomselect top "all"]
$sel writepdb $pdbname
#call psfgen package
package require psfgen
#standard reset
resetpsf
#load topology file
foreach files $topologyfile {
	topology $files
}
#standard alias masking
pdbalias residue HIS HSD
#loop through segments and add protons or bonds as necessary, then write pdb file
foreach segid $seglist {
	#extract segment $segid from $pdbname 
	segment $segid {
		pdb ${pdbid}_${segid}_${version}.pdb
	}
	
}
foreach segid $seglist {
	set hemfe [atomselect top "chain $segid and element Fe"]
	set hemlist [$hemfe get resid]
	set cys34list {}
	set cys34seglist {}
	set cys37list {}
	set cys37seglist {}
	foreach hemid $hemlist {
		set cys34 [atomselect top "element S and within 3 of {name CAB and chain $segid and resid $hemid}"]
		lappend cys34list [$cys34 get resid]
		lappend cys34seglist [$cys34 get segname]
		set cys37 [atomselect top "element S and within 3 of {name CAC and chain $segid and resid $hemid}"]
		lappend cys37list [$cys37 get resid]
		lappend cys37seglist [$cys37 get segname]
	}
	
	#Patch for CYS 34 & 37
	foreach cys34id $cys34list cys34segid $cys34seglist cys37id $cys37list cys37segid $cys37seglist hemid $hemlist {
		patch LINKC34 $cys34segid:$cys34id $segid:$hemid
		patch LINKC37 $cys37segid:$cys37id $segid:$hemid
	}
}
#standard regeneration for psf file
regenerate angles dihedrals
#Patch for HEME to His link	
foreach segid $seglist {
	set hemfe [atomselect top "chain $segid and element Fe"]
	set hemlist [$hemfe get resid]
	set hislist {}
	set hisseglist {}
	foreach hemid $hemlist {
		set hissel [atomselect top "name NE2 and within 5 of {element Fe and resid $hemid and chain $segid}"]
		set hislist [$hissel get resid]
		set hisseglist [$hissel get segname]
		foreach hisid $hislist hissegid $hisseglist {
			patch PHEM $hissegid:$hisid $segid:$hemid
		}
	}
}	
#extract coordinate for segment #segid from $pdbname
foreach segid $seglist {
	coordpdb ${pdbid}_${segid}_${version}.pdb $segid
}
#guess coordinate for missing atoms (mostly just hydrogen)
guesscoord
#write pdb & psf files
writepsf ${pdbid}_pro_${version}.psf
writepdb ${pdbid}_pro_${version}.pdb
#add element identifier for hydrogen
set mol2 [mol new ${pdbid}_pro_${version}.pdb]
set sel [atomselect $mol2 "hydrogen"]
$sel set element H
set sel [atomselect $mol2 "all"]
$sel writepdb ${pdbid}_pro_${version}.pdb
exit
