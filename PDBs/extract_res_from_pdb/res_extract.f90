!--------------------------------------------------------------------
!--------------------------------------------------------------------
program res_extract
!--------------------------------------------------------------------
!--------------------------------------------------------------------

!--------------------------------------------------------------------
! Modules and Global Variables
!--------------------------------------------------------------------
use basekinds
!--------------------------------------------------------------------
!
  implicit none
!
!--------------------------------------------------------------------

!! error variable
  integer(kind_integer) ::ierr = 0

!! loop variables
  integer(kind_integer) :: j,k,l,m = 0
  integer(kind_integer) :: a,b,c,d = 0

!! user options
  character(len=32) :: input = ''
  character(len=32) :: input2 = ''
  character(len=32) :: file_name = ''
  character(len=32) :: options_name = ''
  character(len=32) :: output_name = 'aoi'
  real(kind_double) :: frac_charge = 0.90_kind_double
  integer(kind_integer) :: skip_lines = 0
  logical :: unnormalized = .false.
  logical :: minimal = .false.
  logical :: protonate = .false.
  logical :: noCOO = .false.
  logical :: subs_alpha = .false.
  logical :: methyl_alpha = .false.
  logical :: follmer = .false.

!! file opening
  integer(kind_integer) :: funit,funit2,funit3 = 0
  integer(kind_integer) :: funit4,funit5 = 0
  logical :: file_exists = .false.
  character(len=80) :: file_string = ''
  character(len=32) :: options_string(10) = ''
  character(len=8) :: word_string(13) = ''
  character(len=32) :: n_atoms_string = ''
  character(len=2) :: element1 = ''
  character(len=2) :: element2 = ''
  character(len=1) :: freeze = ' '
  character(len=1) :: freeze_default = ' '
  integer(kind_integer) :: n_words = 0
  integer(kind_integer) :: n_residues = 0
  character(len=4), allocatable :: residue_index(:)
  character(len=2), allocatable :: residue_chain(:)

!! data from file header
  integer(kind_integer) :: n_atoms = 0

!! atom of interest
  logical :: atom_of_interest = .false.

!! previous res ID
  character(len=8) :: prev_resID = ''
!! previous res name
  character(len=8) :: prev_resname = ''
!! previous seg name
  character(len=8) :: prev_segname = ''

!! position vector in angstroms
  real(kind_double) :: angstrom_vec(3) = 0.0d0
!! position vector in bohr
  real(kind_double) :: bohr_vec(3) = 0.0d0
!! dummy variable for resID
  integer(kind_integer) :: resID = 0

!! array for carboxylate protonation
  real(kind_double) :: carboxyl(3,6) = 0.0d0


!! checking command line options:
  j = command_argument_count()
!! loop over command line
  k = 1

  if (j.gt.0) then

    do 
      call get_command_argument(k,value=input,status=ierr)
      if (ierr.ne.0) stop

      if ((input.eq.'-help').or.(input.eq.'--help')) then

        print *, 'Getting some atoms of interest from a heme protein pdb program'
        print *, ' data output to aoi.pdb, aoi.xyz, aoi.coord.'
        print *, ''
        print *, 'Maximum file line length is 80 (adjusted in source code)'
        print *, ''

        print *, 'options:'
        print *, '--help             display this message'
        print *, ''

        print *, '-file <*.pdb>      file name for file containing'
        print *, '                   the pdb data. *REQUIRED*'
        print *, '                   Limit of 32 character filename.'
        print *, ''

        print *, '-output <*>        name for outputs containing'
        print *, '                   the selected atoms, the'
        print *, '                   correct file extension is appended.'
        print *, '                   Limit of 32 characters.'
        print *, '                   default: aoi'
        print *, ''

        print *, '-options <*>       file name for file containing'
        print *, '                   the list of atoms to select.'
        print *, '                   *REQUIRED*'
        print *, '                   Limit of 32 character filename.'
        print *, ''

        print *, '-example           print example options file.'
        print *, ''

        print *, '-minimal           Further truncate HEC into porphyrin ring.'
        print *, ''

        print *, '-protonate         Protonate propanoiates of HEC.'
        print *, ''

        print *, '-noCOO             Substitute propanoiates with methyl.'
        print *, ''

        print *, '-freeze            Freeze atoms present in file'
        print *, ''

        print *, '-follmer_freeze    Freeze Fe,alpha and beta carbon'
        print *, ''

        print *, '-subs_alpha        Substitute Alpha carbon with hydrogen'
        print *, ''

        print *, '-methyl_alpha      Substitute Alpha carbon with Methyl'
        print *, ''

        stop

      else if (input.eq.'-example') then
        print *, 'number_of_atoms= n_atoms'
        print *, 'number_of_residues= 10'
        print *, 'residue= 328   chain= A'
        print *, 'residue= 331   chain= A'
        print *, 'residue= 332   chain= A'
        print *, 'residue= 16    chain= B'
        print *, 'residue= 501   chain= A'
        print *, 'residue= 110   chain= A'
        print *, 'residue= 239   chain= A'
        print *, 'residue= 242   chain= A'
        print *, 'residue= 243   chain= A'
        print *, 'residue= 502   chain= A'
        print *, ''
        stop

      else if (input.eq.'-file') then

        k = k + 1
        call get_command_argument(k,value=input2,status=ierr)
        if (ierr.ne.0) exit
        read(input2,*,iostat=ierr) file_name
        print *, 'reading pdb data in file: ',input2
        if (ierr.ne.0) exit

      else if (input.eq.'-output') then

        k = k + 1
        call get_command_argument(k,value=input2,status=ierr)
        if (ierr.ne.0) exit
        read(input2,*,iostat=ierr) output_name
        print *, 'output in files: ',input2
        if (ierr.ne.0) exit

      else if (input.eq.'-options') then

        k = k + 1
        call get_command_argument(k,value=input2,status=ierr)
        if (ierr.ne.0) exit
        read(input2,*,iostat=ierr) options_name
        print *, 'reading options in file: ',input2
        if (ierr.ne.0) exit

      else if (input.eq.'-minimal') then

        minimal = .true.
        print *, 'Minimal Porphyrin for HEC!'

      else if (input.eq.'-protonate') then

        protonate = .true.
        print *, 'Protonate HEC propanoiates to propanoic acid!'

      else if (input.eq.'-noCOO') then

        noCOO = .true.
        print *, 'Substitute HEC propanoiates with methyl!'

      else if (input.eq.'-freeze') then

        freeze_default = 'f'
        print *, 'Freeze all in-file atoms!'

      else if (input.eq.'-follmer_freeze') then

        follmer = .true.
        print *, 'Freeze Fe, alpha and beta carbons!'

      else if (input.eq.'-subs_alpha') then

        subs_alpha = .true.
        print *, 'Substitute Alpha carbons with Hydrogen!'

      else if (input.eq.'-methyl_alpha') then

        methyl_alpha = .true.
        print *, 'Substitute Alpha carbons with Methyl!'

      else if (input.eq.'>') then
        exit
      else if (input.eq.'>>') then
        exit
      else if (input.eq.'|') then
        exit
      end if

      k = k + 1
      if (k.gt.j) exit

    end do
  end if 

!! sanity check
  if (ierr.ne.0) then
    print *, 'faulty command line input failed to match options!'
    stop
  end if
  if (file_name.eq.'') then
    print *, 'No file name provided!'
    stop
  end if
  if (options_name.eq.'') then
    print *, 'No options file name provided!'
    stop
  end if
  if (protonate.and.minimal) then
    print *, 'Not possible to protonate minimal porphyrin ring!'
    stop
  end if
  if (protonate.and.noCOO) then
    print *, 'Not reasonable to protonate methyl!'
    stop
  end if
  if (noCOO.and.minimal) then
    print *, 'Minimal porphyrin ring has no methyl groups!'
    stop
  end if
  if (subs_alpha.and.methyl_alpha) then
    print *, 'Alpha carbon can only be replaced once!'
    stop
  end if
  if (follmer.and.(freeze_default.eq.'f')) then
    print *, 'Overlapping freeze options detected.'
    stop
  end if

!! check for input file
  inquire(file=file_name,exist=file_exists)
  if (.not.file_exists) then
    print *, 'file to be read does not exist!'
    stop
  end if

!! open options file
  inquire(file=options_name,exist=file_exists)
  if (.not.file_exists) then
    print *, 'options file does not exist!'
    stop
  end if
  call find_free_file_unit(funit5,ierr)
  if (ierr.ne.0) then
    print *, 'No free file units!'
    stop
  end if
  open(unit=funit5,file=options_name,action='read',iostat=ierr)

  read(unit=funit5,fmt='(a)',iostat=ierr) file_string
  if (ierr.ne.0) then
    print *, 'Problem reading options number_of_atoms'
    close(unit=funit5,iostat=ierr,status='keep')
    stop
  end if
  options_string = ''
  call parse_line(file_string,options_string,n_words)
  if (n_words.le.1) then
    print *, 'Problem parsing options number_of_atoms'
    close(unit=funit5,iostat=ierr,status='keep')
    stop
  end if
  n_atoms_string = options_string(2)
  read(unit=funit5,fmt='(a)',iostat=ierr) file_string
  if (ierr.ne.0) then
    print *, 'Problem reading options number_of_residues'
    close(unit=funit5,iostat=ierr,status='keep')
    stop
  end if
  options_string = ''
  call parse_line(file_string,options_string,n_words)
  if (n_words.le.1) then
    print *, 'Problem parsing options number_of_residues'
    close(unit=funit5,iostat=ierr,status='keep')
    stop
  end if
  read(options_string(2),*) n_residues
  allocate(residue_index(n_residues))
  allocate(residue_chain(n_residues))
  residue_index = '-99'
  residue_chain = 'nn'
  do j = 1, n_residues
    read(unit=funit5,fmt='(a)',iostat=ierr) file_string
    if (ierr.ne.0) then
      print *, 'Problem reading options for index ',j
      close(unit=funit5,iostat=ierr,status='keep')
      stop
    end if
    options_string = ''
    call parse_line(file_string,options_string,n_words)
    if (n_words.le.1) then
      print *, 'Problem parsing options for index ',j
      close(unit=funit5,iostat=ierr,status='keep')
      stop
    end if
    do k = 1, n_words-1
      if(options_string(k).eq.'residue=') then
        residue_index(j) = options_string(k+1)
      else if(options_string(k).eq.'chain=') then
        residue_chain(j) = options_string(k+1)
      end if
    end do
  end do

!! end options read, begin PDB read
  close(unit=funit5,iostat=ierr,status='keep')

!! open input PDB file
  call find_free_file_unit(funit,ierr)
  if (ierr.ne.0) then
    print *, 'No free file units!'
    stop
  end if
  open(unit=funit,file=file_name,action='read',iostat=ierr)


!! open output file
  call find_free_file_unit(funit2,ierr)
  if (ierr.ne.0) then
    print *, 'No free file units!'
    stop
  end if
  open(unit=funit2,file=trim(output_name)//'.xyz',action='write',iostat=ierr)
  write(unit=funit2,fmt='(a)',iostat=ierr) n_atoms_string
  write(unit=funit2,fmt='(a)',iostat=ierr) ''
  call find_free_file_unit(funit3,ierr)
  if (ierr.ne.0) then
    print *, 'No free file units!'
    stop
  end if
  open(unit=funit3,file=trim(output_name)//'.coord',action='write',iostat=ierr)
  write(unit=funit3,fmt='(a)',iostat=ierr) '$coord'
  call find_free_file_unit(funit4,ierr)
  if (ierr.ne.0) then
    print *, 'No free file units!'
    stop
  end if
  open(unit=funit4,file=trim(output_name)//'.pdb',action='write',iostat=ierr)
  write(unit=funit4,fmt='(a)',iostat=ierr) file_string


!! Loop until first atom keyword
  j = 0
  do
    j = j + 1
    read(unit=funit,fmt='(a)',iostat=ierr) file_string
    if (ierr.ne.0) then
      print *, 'Problem reading file line: ',j
      close(unit=funit,iostat=ierr,status='keep')
      stop
    end if
    word_string = ''
    call parse_pdb_line(file_string,word_string,n_words)
    if (n_words.le.0) then
      print *, 'Problem reading file line: ',j
      print *, file_string
      close(unit=funit,iostat=ierr,status='keep')
      stop
    end if
    if (trim(word_string(1)).eq.'ATOM') then
      exit
    end if
  end do

!! read atoms list
  j = 1
  k = 0
  do

!! test if line belongs to residues meeting search criteria
    atom_of_interest = .true.
    do l = 1, n_residues
      if ((residue_index(l).eq.'-99').and.(residue_chain(l).eq.word_string(5))) then
        atom_of_interest = .true.
        exit
      else if ((residue_index(l).eq.word_string(6)).and.(residue_chain(l).eq.'nn')) then
        atom_of_interest = .true.
        exit
      else if ((residue_index(l).eq.word_string(6)).and.(residue_chain(l).eq.word_string(5))) then
        atom_of_interest = .true.
        exit
      else
        atom_of_interest = .false.
      end if
    end do

!! further match residue atom, for inclusion, substitution, or deletion
    freeze = freeze_default
    element1 = word_string(13)
    if (atom_of_interest) then
      if (trim(word_string(4)).eq.'HEC') then
        if (minimal) then
          if (trim(word_string(3)).eq.'CHA') then
          else if (trim(word_string(3)).eq.'HA') then
          else if (trim(word_string(3)).eq.'HHA') then
          else if (trim(word_string(3)).eq.'CHB') then
          else if (trim(word_string(3)).eq.'HHB') then
          else if (trim(word_string(3)).eq.'HB') then
          else if (trim(word_string(3)).eq.'CHC') then
          else if (trim(word_string(3)).eq.'HHC') then
          else if (trim(word_string(3)).eq.'HC') then
          else if (trim(word_string(3)).eq.'CHD') then
          else if (trim(word_string(3)).eq.'HHD') then
          else if (trim(word_string(3)).eq.'HD') then
          else if (trim(word_string(3)).eq.'NA') then
          else if (trim(word_string(3)).eq.'C1A') then
          else if (trim(word_string(3)).eq.'C2A') then
          else if (trim(word_string(3)).eq.'C3A') then
          else if (trim(word_string(3)).eq.'C4A') then
          else if (trim(word_string(3)).eq.'CMA') then
            element1 = 'H'
            freeze = ' '
          else if (trim(word_string(3)).eq.'CAA') then
            element1 = 'H'
            freeze = ' '
          else if (trim(word_string(3)).eq.'NB') then
          else if (trim(word_string(3)).eq.'C1B') then
          else if (trim(word_string(3)).eq.'C2B') then
          else if (trim(word_string(3)).eq.'C3B') then
          else if (trim(word_string(3)).eq.'C4B') then
          else if (trim(word_string(3)).eq.'CMB') then
            element1 = 'H'
            freeze = ' '
          else if (trim(word_string(3)).eq.'CAB') then
            element1 = 'H'
            freeze = ' '
          else if (trim(word_string(3)).eq.'NC') then
          else if (trim(word_string(3)).eq.'C1C') then
          else if (trim(word_string(3)).eq.'C2C') then
          else if (trim(word_string(3)).eq.'C3C') then
          else if (trim(word_string(3)).eq.'C4C') then
          else if (trim(word_string(3)).eq.'CMC') then
            element1 = 'H'
            freeze = ' '
          else if (trim(word_string(3)).eq.'CAC') then
            element1 = 'H'
            freeze = ' '
          else if (trim(word_string(3)).eq.'ND') then
          else if (trim(word_string(3)).eq.'C1D') then
          else if (trim(word_string(3)).eq.'C2D') then
          else if (trim(word_string(3)).eq.'C3D') then
          else if (trim(word_string(3)).eq.'C4D') then
          else if (trim(word_string(3)).eq.'CMD') then
            element1 = 'H'
            freeze = ' '
          else if (trim(word_string(3)).eq.'CAD') then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else if (noCOO) then
          if (trim(word_string(3)).eq.'CBA') then
            element1 = 'H'
            freeze = ' '
          else if (trim(word_string(3)).eq.'HBA1') then
            atom_of_interest = .false.
          else if (trim(word_string(3)).eq.'HBA2') then
            atom_of_interest = .false.
          else if (trim(word_string(3)).eq.'CGA') then
            atom_of_interest = .false.
          else if (trim(word_string(3)).eq.'O1A') then
            atom_of_interest = .false.
          else if (trim(word_string(3)).eq.'O2A') then
            atom_of_interest = .false.
          else if (trim(word_string(3)).eq.'CBD') then
            element1 = 'H'
            freeze = ' '
          else if (trim(word_string(3)).eq.'HBD1') then
            atom_of_interest = .false.
          else if (trim(word_string(3)).eq.'HBD2') then
            atom_of_interest = .false.
          else if (trim(word_string(3)).eq.'CGD') then
            atom_of_interest = .false.
          else if (trim(word_string(3)).eq.'O1D') then
            atom_of_interest = .false.
          else if (trim(word_string(3)).eq.'O2D') then
            atom_of_interest = .false.
          end if
        end if
        if (element1.eq.'FE') then
          element1 = 'Fe'
          atom_of_interest = .true.
          if ( follmer ) freeze = 'f'
        end if
      else if ((trim(word_string(4)).eq.'CYS') .or. &
  &    (trim(word_string(4)).eq.'CYC') .or. &
  &    (trim(word_string(4)).eq.'CYD'))  &
  &    then
        if (trim(word_string(3)).eq.'SG') then
        else if (trim(word_string(3)).eq.'CB') then
          if ( follmer ) freeze = 'f'
        else if (trim(word_string(3)).eq.'HB2') then
        else if (trim(word_string(3)).eq.'HB3') then
        else if (trim(word_string(3)).eq.'CA') then
          if ( follmer ) freeze = 'f'
          if ( subs_alpha ) then
            element1 = 'H'
            freeze = ' '
          end if
          print *, 'alpha carbon at: ', (k+1)
        else if (trim(word_string(3)).eq.'N') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else if (trim(word_string(3)).eq.'HA') then
          if ( .not. methyl_alpha ) atom_of_interest = .false.
        else if (trim(word_string(3)).eq.'C') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else 
          atom_of_interest = .false.
        end if
      else if ((trim(word_string(4)).eq.'HSD') .or. &
  &    (trim(word_string(4)).eq.'HIS')) then
        if (trim(word_string(3)).eq.'CA') then
          if ( follmer ) freeze = 'f'
          if ( subs_alpha ) then
            element1 = 'H'
            freeze = ' '
          end if
          print *, 'alpha carbon at: ', (k+1)
        else if (trim(word_string(3)).eq.'CB') then
          if ( follmer ) freeze = 'f'
        else if (trim(word_string(3)).eq.'HB1') then
        else if (trim(word_string(3)).eq.'HB2') then
        else if (trim(word_string(3)).eq.'HB3') then
        else if (trim(word_string(3)).eq.'ND1') then
        else if (trim(word_string(3)).eq.'HD1') then
        else if (trim(word_string(3)).eq.'CG') then
        else if (trim(word_string(3)).eq.'CE1') then
        else if (trim(word_string(3)).eq.'HE1') then
        else if (trim(word_string(3)).eq.'NE2') then
        else if (trim(word_string(3)).eq.'CD2') then
        else if (trim(word_string(3)).eq.'HD2') then
        else if (trim(word_string(3)).eq.'N') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else if (trim(word_string(3)).eq.'HA') then
          if ( .not. methyl_alpha ) atom_of_interest = .false.
        else if (trim(word_string(3)).eq.'C') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else
          atom_of_interest = .false.
        end if
      else if (trim(word_string(4)).eq.'MET') then
        if (trim(word_string(3)).eq.'CA') then
          if ( follmer ) freeze = 'f'
          if ( subs_alpha ) then
            element1 = 'H'
            freeze = ' '
          end if
          print *, 'alpha carbon at: ', (k+1)
        else if (trim(word_string(3)).eq.'CB') then
          if ( follmer ) freeze = 'f'
        else if (trim(word_string(3)).eq.'CG') then
        else if (trim(word_string(3)).eq.'SD') then
        else if (trim(word_string(3)).eq.'CE') then
        else if (trim(word_string(3)).eq.'HB2') then
        else if (trim(word_string(3)).eq.'HB3') then
        else if (trim(word_string(3)).eq.'HG2') then
        else if (trim(word_string(3)).eq.'HG3') then
        else if (trim(word_string(3)).eq.'HE1') then
        else if (trim(word_string(3)).eq.'HE2') then
        else if (trim(word_string(3)).eq.'HE3') then
        else if (trim(word_string(3)).eq.'N') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else if (trim(word_string(3)).eq.'HA') then
          if ( .not. methyl_alpha ) atom_of_interest = .false.
        else if (trim(word_string(3)).eq.'C') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else
          atom_of_interest = .false.
        end if
      else if (trim(word_string(4)).eq.'ILE') then
        if (trim(word_string(3)).eq.'CA') then
          if ( follmer ) freeze = 'f'
          if ( subs_alpha ) then
            element1 = 'H'
            freeze = ' '
          end if
          print *, 'alpha carbon at: ', (k+1)
        else if (trim(word_string(3)).eq.'CB') then
          if ( follmer ) freeze = 'f'
        else if (trim(word_string(3)).eq.'HB') then
        else if (trim(word_string(3)).eq.'1HG2') then
        else if (trim(word_string(3)).eq.'2HG2') then
        else if (trim(word_string(3)).eq.'3HG2') then
        else if (trim(word_string(3)).eq.'CG1') then
        else if (trim(word_string(3)).eq.'1HG1') then
        else if (trim(word_string(3)).eq.'2HG2') then
        else if (trim(word_string(3)).eq.'CD') then
        else if (trim(word_string(3)).eq.'HD1') then
        else if (trim(word_string(3)).eq.'HD2') then
        else if (trim(word_string(3)).eq.'HD3') then
        else if (trim(word_string(3)).eq.'N') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else if (trim(word_string(3)).eq.'HA') then
          if ( .not. methyl_alpha ) atom_of_interest = .false.
        else if (trim(word_string(3)).eq.'C') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else
          atom_of_interest = .false.
        end if
      else if (trim(word_string(4)).eq.'PHE') then
        if (trim(word_string(3)).eq.'CA') then
          if ( follmer ) freeze = 'f'
          if ( subs_alpha ) then
            element1 = 'H'
            freeze = ' '
          end if
          print *, 'alpha carbon at: ', (k+1)
        else if (trim(word_string(3)).eq.'CB') then
          if ( follmer ) freeze = 'f'
        else if (trim(word_string(3)).eq.'HB1') then
        else if (trim(word_string(3)).eq.'HB2') then
        else if (trim(word_string(3)).eq.'CG') then
        else if (trim(word_string(3)).eq.'CD1') then
        else if (trim(word_string(3)).eq.'HD1') then
        else if (trim(word_string(3)).eq.'CE1') then
        else if (trim(word_string(3)).eq.'HE1') then
        else if (trim(word_string(3)).eq.'CZ') then
        else if (trim(word_string(3)).eq.'HZ') then
        else if (trim(word_string(3)).eq.'CD2') then
        else if (trim(word_string(3)).eq.'HD2') then
        else if (trim(word_string(3)).eq.'CE2') then
        else if (trim(word_string(3)).eq.'HE2') then
        else if (trim(word_string(3)).eq.'N') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else if (trim(word_string(3)).eq.'HA') then
          if ( .not. methyl_alpha ) atom_of_interest = .false.
        else if (trim(word_string(3)).eq.'C') then
          if ( methyl_alpha ) then
            element1 = 'H'
            freeze = ' '
          else
            atom_of_interest = .false.
          end if
        else
          atom_of_interest = .false.
        end if
      else 
        atom_of_interest = .false.
      end if
    end if
!! enter this loop if atom is what we want
    if (atom_of_interest) then
      k = k + 1
!! extra comment lines
 !     if ((word_string(4).ne.prev_resname).or.&
 ! &       (word_string(5).ne.prev_segname).or.&
 ! &       (word_string(6).ne.prev_resID)) then
 !        write(unit=funit2,fmt='(a)',iostat=ierr) &
 !  &       '# '// &
 !  &       trim(word_string(4))//trim(word_string(6))// &
 !  &       ' Chain '//trim(word_string(5))
 !       write(unit=funit3,fmt='(a)',iostat=ierr) &
 ! &       '# '// &
 ! &       trim(word_string(4))//trim(word_string(6))// &
 ! &       ' Chain '//trim(word_string(5))
 !     end if
      write(unit=funit4,fmt='(a)',iostat=ierr) file_string
      write(unit=funit2,fmt='(a)',iostat=ierr) &
  &    element1//' '//trim(word_string(7))//' '// &
  &    trim(word_string(8))//' '//trim(word_string(9))
      read(word_string(7),*) angstrom_vec(1)
      read(word_string(8),*) angstrom_vec(2)
      read(word_string(9),*) angstrom_vec(3)
      bohr_vec = angstrom_vec/bohr
      call element_to_lower(element1,element2)
      write(unit=funit3,fmt='(f9.4,x,f9.4,x,f9.4,x,a2,x,a1)',iostat=ierr) &
  &     bohr_vec,element2,freeze
!! generate carboxylate positions for protonation
      if (protonate.and.(trim(word_string(4)).eq.'HEC')) then
        if (trim(word_string(3)).eq.'CGA') then
          carboxyl(1:3,1) = angstrom_vec
        else if (trim(word_string(3)).eq.'O1A') then
          carboxyl(1:3,2) = angstrom_vec
        else if (trim(word_string(3)).eq.'O2A') then
          carboxyl(1:3,3) = angstrom_vec
        else if (trim(word_string(3)).eq.'CGD') then
          carboxyl(1:3,4) = angstrom_vec
        else if (trim(word_string(3)).eq.'O1D') then
          carboxyl(1:3,5) = angstrom_vec
        else if (trim(word_string(3)).eq.'O2D') then
          carboxyl(1:3,6) = angstrom_vec
        end if
      end if
      prev_resname = word_string(4)
      prev_segname = word_string(5)
      prev_resID = word_string(6)
    end if

!! read next line
    j = j + 1
    read(unit=funit,fmt='(a)',iostat=ierr) file_string
    if (ierr.ne.0) then
      print *, 'Problem reading atom index: ',j
      close(unit=funit,iostat=ierr,status='keep')
      stop
    end if
    word_string = ''
    call parse_pdb_line(file_string,word_string,n_words)
    if (n_words.le.0) then
      print *, 'Problem reading atom index: ',j
      print *, file_string
      close(unit=funit,iostat=ierr,status='keep')
      stop
    end if
!! detect end of HEC res to trigger protonation script
    if (protonate) then
      if ((trim(prev_resname).eq.'HEC').and. &
  &      atom_of_interest.and. &
  &      ((word_string(4).ne.prev_resname).or.&
  &       (word_string(5).ne.prev_segname).or.&
  &       (word_string(6).ne.prev_resID))) then
        k = k + 2
        element1 = 'H'
        freeze = ' '
        angstrom_vec = carboxyl(:,2) + carboxyl(:,3) - carboxyl(:,1)
        write(unit=funit2,fmt='(a2,x,f6.3,x,f6.3,x,f6.3)',iostat=ierr) &
  &      element1,angstrom_vec
        write(unit=funit4,fmt='(a32,f6.3,2x,f6.3,2x,f6.3,a24)',iostat=ierr) &
  &      'HETATM    ?    ? HEC ?   ?      ',angstrom_vec,&
  &      '  1.00  1.38           H'
        bohr_vec = angstrom_vec/bohr
        call element_to_lower(element1,element2)
        write(unit=funit3,fmt='(f9.4,x,f9.4,x,f9.4,x,a2,x,a1)',iostat=ierr) &
  &       bohr_vec,element2,freeze
        angstrom_vec = carboxyl(:,5) + carboxyl(:,6) - carboxyl(:,4)
        write(unit=funit2,fmt='(a2,x,f6.3,x,f6.3,x,f6.3)',iostat=ierr) &
  &      element1,angstrom_vec
        write(unit=funit4,fmt='(a32,f6.3,2x,f6.3,2x,f6.3,a24)',iostat=ierr) &
  &      'HETATM    ?    ? HEC ?   ?      ',angstrom_vec,&
  &      '  1.00  1.38           H'
        bohr_vec = angstrom_vec/bohr
        call element_to_lower(element1,element2)
        write(unit=funit3,fmt='(f9.4,x,f9.4,x,f9.4,x,a2,x,a1)',iostat=ierr) &
  &       bohr_vec,element2,freeze
        carboxyl = 0.0d0
      end if
    end if
!! all the exit conditions
!! TODO: find all the not exit conditions
    if (trim(word_string(1)).eq.'END') then
      exit
    else if ((trim(word_string(1)).eq.'TER') .and. & 
  &     (word_string(2).eq.'')) then
      exit
    else if (trim(word_string(1)).eq.'CONECT') then
      exit
    end if
  end do

  n_atoms = k

  print *, 'number of atoms selected: ',n_atoms

!! Done with file reading/writing
  deallocate(residue_index,residue_chain)
  close(unit=funit,iostat=ierr,status='keep')
  close(unit=funit2,iostat=ierr,status='keep')
  write(unit=funit3,fmt='(a)',iostat=ierr) '$end'
  close(unit=funit3,iostat=ierr,status='keep')
  close(unit=funit4,iostat=ierr,status='keep')


!--------------------------------------------------------------------
!--------------------------------------------------------------------
end program res_extract
!--------------------------------------------------------------------
!--------------------------------------------------------------------

!! subroutine to parse atom lines in .pdb files
subroutine parse_pdb_line(file_string,word_string,n_words)

use basekinds
  implicit none

  character(len=80), intent(in) :: file_string
  character(len=8), intent(out) :: word_string(13)
  integer(kind_integer), intent(out) :: n_words


  word_string(1) = file_string(1:4)
  word_string(2) = adjustl(file_string(5:11))
  word_string(3) = adjustl(file_string(12:16))
  word_string(4) = adjustl(file_string(17:20))
  word_string(5) = adjustl(file_string(21:22))
  word_string(6) = adjustl(file_string(23:26))
  word_string(7) = adjustl(file_string(31:38))
  word_string(8) = adjustl(file_string(39:46))
  word_string(9) = adjustl(file_string(47:54))
  word_string(10) = adjustl(file_string(55:60))
  word_string(11) = adjustl(file_string(61:66))
  word_string(12) = adjustl(file_string(67:73))
! Character 74 is weird in PDB:7lq5, TODO figure out
  word_string(13) = adjustl(file_string(75:78))
  n_words = 13

end subroutine parse_pdb_line

subroutine element_to_lower(strIn,strOut)
! Adapted from http://www.star.le.ac.uk/~cgp/fortran.html (25 May 2012)
! Original author: Clive Page
use basekinds

  implicit none

  character(len=2), intent(in) :: strIn
  character(len=2) :: strOut
  integer(kind_integer) :: i,j

  do i = 1, 2
    j = iachar(strIn(i:i))
    if (j.ge.iachar("A") .and. j.le.iachar("Z") ) then
      strOut(i:i) = achar(iachar(strIn(i:i))+32)
    else
      strOut(i:i) = strIn(i:i)
    end if
  end do

end subroutine element_to_lower

