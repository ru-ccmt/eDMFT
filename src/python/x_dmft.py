#!/usr/bin/env python
# @Copyright 2007 Kristjan Haule
import math
import optparse
import os
import re
import shutil
import subprocess
import sys

from dft_runlog import failure_case, log_launch, report_failure, run_command
from dft_field_steps import has_spin_orbit, run_lapw0, run_lapw2


def main(argv):
    parser = command_parser()
    step, flags = parse_step(argv, parser)

    # Field steps accept native WIEN2k flags as well as eDMFT options.
    if step == 'lapw0':
        return run_lapw0(flags)
    if step == 'lapw2':
        return run_lapw2(flags)

    options, w2k, dmfe = band_dmft_options(step, flags, parser)
    cmplx = 'c' if options.c else ''
    para = '_x' if options.para else ''
    updn = ''
    if options.up:
        updn = 'up'
    if options.dn:
        updn = 'dn'
    if step in ('lapw1', 'lapwso') and not options.def_only:
        # The installed band executables are dftKS/dftso, including when the
        # caller relies on the historical default and omits the backend flag.
        invocation = [step] + ['--edmft' if flag == '--emdft' else flag for flag in flags]
        if not options.case_name:
            invocation.extend(['-f', w2k.case])
        if not options.edmft:
            invocation.append('--edmft')
        log_launch('x_dmft.py', invocation)
    if step == 'lapw1':
        return run_lapw1(options, w2k, dmfe, cmplx, para, updn)
    if step == 'lapwso':
        return run_lapwso(options, w2k, dmfe, cmplx, para)
    return run_dmft_step(step, options, w2k, dmfe, cmplx, para, updn)


def band_dmft_options(step, flags, parser):
    # Band and DMFT steps use the original x_dmft options.
    aliases = {'-so': '--so', '-up': '--up', '-dn': '--dn'}
    options, extra = parser.parse_args([aliases.get(flag, flag) for flag in flags])
    if step is None or extra:
        parser.error('expected exactly one calculation step')
    if options.edmft and step not in ('lapw1', 'lapwso'):
        parser.error('--edmft is a DFT-step option')
    if step != 'dmft2' and (options.w2k or options.execute_only or options.response_config or options.no_response):
        parser.error('response and --execute-only options require dmft2')
    if options.execute_only and options.def_only:
        parser.error('--execute-only cannot be combined with -d')

    import utils
    dmfe = utils.DmftEnvironment()
    w2k = utils.W2kEnvironment()
    if options.case_name:
        if not os.path.isfile(options.case_name + '.struct'):
            parser.error('missing structure for -f ' + options.case_name)
        w2k.case = options.case_name
    if not options.c and os.path.isfile(w2k.case+'.in1c') and os.path.getsize(w2k.case+'.in1c') > 0:
        print('Found '+w2k.case+'.in1c, using complex LAPW bands.')
        options.c = True

    return options, w2k, dmfe


def parse_step(argv, parser):
    """Accept both 'lapw2 -f CASE' and '-f CASE lapw2', even for a case named lapw2."""
    commands = ('lapw0', 'lapw1', 'lapwso', 'lapw2',
                'dmft0', 'dmft1', 'dmft2', 'dmftp', 'dmftu', 'dmftgk', 'mu')
    # The legacy parser knows its own option arities. These additional options
    # belong to the independent field workers or the native WIEN2k x script.
    field_arity = {'--field-fft': 3, '--band-solver': 1, '-vsp': 1, '-scratch': 1,
                   '-emin': 1, '-emax': 1, '-all': 2, '-rxesw': 2, '-settol': 1,
                   '-wf': 1, '-efermi': 1, '-job': 1, '-save': 1}
    index = 0
    while index < len(argv):
        word = argv[index]
        if word in commands:
            return word, argv[:index] + argv[index+1:]
        option = parser.get_option(word)
        if option and option.takes_value():
            index += option.nargs
        else:
            index += field_arity.get(word, 0)
        index += 1
    return None, argv


def getTemperature():
    if os.path.exists('params.dat'):
        exec(compile(open('params.dat', "rb").read(), 'params.dat', 'exec'))
        # get locals variables from params.dat
        vglobl={}
        vlocal={}
        exec(compile(open('params.dat', "rb").read(), 'params.dat', 'exec'),vglobl, vlocal)
        iparams0 = vlocal['iparams0']
        if 'T' in iparams0:
            Temperature = iparams0['T'][0]
        elif 'beta' in iparams0:
            Temperature = 1./iparams0['beta'][0]
        else:
            Temperature = 1e-10
    else:
        fi = open('sig.inp')
        next(fi) # s_oo
        next(fi) # Edc
        om0 = float(next(fi).split()[0])
        Temperature=om0/math.pi
        print('Temperature set to ', Temperature)
    return Temperature
    
def FindChemicalPotential(case, updn):
    # Looking for the LDA chemical potential
    Ry2eV = 13.60569193
    EF_found = False

    if os.path.isfile(case+'.in2'):
        fname = case+".in2"
    elif os.path.isfile(case+'.in2c'):
        fname = case+".in2c"
    else:
        raise Exception("Failed to determine number of electrons. You should have case.in2 or case.in2c file!")
        
    lines = open(fname, 'r').readlines()
    NOE = float(lines[1].split()[1])
    print('NOE=', NOE)
        
    fname = case+".scf2"
    if os.path.isfile(fname):
        fscf = open(fname, 'r')
        print("opening", fname)
    elif os.path.isfile(fname+updn):
        fscf = open(fname+updn, 'r')
        print("opening", fname+updn)
    else:
        fscf = None

    if fscf is not None:
        lines = fscf.readlines()
        for line in lines:
            if re.match(r':FER', line) is not None:
                EF = float(line[38:])*Ry2eV
                print('Ef=', EF)
                EF_found = True

    # The previous DMFT chemical potential
    if  os.path.isfile('EF.dat'):
        fmu = open('EF.dat','r')
        mu = float(next(fmu))
        print('Found DMFT-mu=', mu)
        EF = mu
        EF_found = True

    if not EF_found:
        fname = case+".scf"
        if os.path.isfile(fname):
            print("opening", fname)
            f = open(fname, 'r')
            lines = f.readlines()
            if not EF_found:
                for line in lines:
                    if re.match(r':FER', line) is not None:
                        EF = float(line[38:])*Ry2eV
                        print('Ef=', EF)
                        EF_found = True

    if not EF_found:
        raise Exception("Failed to determine chemical potential.")

    return (EF, NOE)

def CheckMatsubara(filename):
    finq =open(filename, 'r')
    next(finq)
    (matsubara, gamma, gammac, nom_def, aom_def, bom_def) = next(finq).split()[:6]
    return int(matsubara)

def PrepareDefinitionFile_dmft1(idmf, mode, case, cixs, updn, dnup, so, para, scratch, cmplx, _band='', m_ext=''):

    IND_CDOS = 500
    IND_UDMF = 501
    IND_S = 80
    IND_G = 180
    IND_D = 280   
    IND_IMP = 380

    fdef = open('dmft'+idmf+'.def', 'w')
    idmf_updn = idmf+updn
    if idmf[-2:]==updn:
        idmf_updn = idmf

    print("%3d, %-20s, %-10s, %-13s, %-4d" % ( 2, "'"+case+".indmf"+idmf+"'",         "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % ( 4, "'"+case+".inso"+"'",               "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % ( 5, "'"+case+".indmfl"+m_ext+"'",             "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % ( 6, "'"+case+".outputdmf"+idmf_updn+"'","'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % ( 7, "'"+case+".in1c"+"'",               "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % ( 8, "'"+case+".scf2"+updn+"'",          "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % ( 9, "'"+scratch+"/"+case+".vector"+so+updn+para+"'", "'old'","'unformatted'",9000), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % (10, "'"+scratch+"/"+case+".vector"+so+dnup+para+"'", "'unknown'","'unformatted'",9000), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % (14, "'"+case+".klist"+_band+"'",        "'old'",    "'formatted'",0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % (18, "'"+case+".vsp"+updn+"'",           "'old'",    "'formatted'",0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % (19, "'"+case+".vsp"+dnup+"'",           "'unknown'","'formatted'",0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % (20, "'"+case+".struct"+"'",             "'old'",    "'formatted'",0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % (21, "'"+case+".scfdmft1"+m_ext+"'",           "'unknown'","'formatted'",0), file=fdef)
    print("%3d, %-20s, %-10s, %-13s, %-4d" % (22, "'"+case+".rotlm"+"'",              "'unknown'","'formatted'",0), file=fdef)

    if mode=='g':
        print("%3d, %-20s, %-10s, %-13s, %-4d" % (IND_CDOS,"'"+case+".cdos"+m_ext+"'",  "'unknown'","'formatted'",0), file=fdef) # total DOS written here

    print("%3d, %-20s, %-10s, %-13s, %-4d" % (59, "'"+case+".energy"+so+dnup+para+"'", "'unknown'","'formatted'",0), file=fdef) #
    print("%3d, %-20s, %-10s, %-13s, %-4d" % (60, "'"+case+".energy"+so+updn+para+"'", "'old'","'formatted'",0), file=fdef) # 

    # Appending to the def file for correlated atoms
    # for each correlated (atom,l)-block one file
    for c in cixs:
        print("%3d, %-20s, %-10s, %-13s, %-4d" % (IND_S+c, "'"+'sig.inp'+str(c)+m_ext+_band+"'",        "'old'",    "'formatted'",0), file=fdef) # self-energy for correlated

        if mode=='g':
            print("%3d, %-20s, %-10s, %-13s, %-4d" % (IND_G+c,"'"+case+'.gc'+str(c)+m_ext+"'",  "'unknown'","'formatted'",0), file=fdef) # only correlated green's functions
            print("%3d, %-20s, %-10s, %-13s, %-4d" % (IND_D+c,"'"+case+'.dlt'+str(c)+m_ext+"'", "'unknown'","'formatted'",0), file=fdef) # delta's for correlated
            print("%3d, %-20s, %-10s, %-13s, %-4d" % (IND_IMP+c,"'"+case+'.Eimp'+str(c)+m_ext+"'", "'unknown'","'formatted'",0), file=fdef) # Impurity levels for correlated
            
    if mode in ['e', 'p']:
        print("%3d, %-20s, %-10s, %-13s, %-4d" % (IND_IMP,"'eigvals"+m_ext+".dat'", "'unknown'","'formatted'",0), file=fdef) # eigenvalues will be stored

    if mode=='u':
        print("%3d, %-20s, %-10s, %-13s, %-4d" % (IND_UDMF,"'Udmft"+m_ext+updn+".0'", "'unknown'","'unformatted'",0), file=fdef) # eigenvalues will be stored

    fdef.close()


def scalar_band_input(case, spin):
    """Find the scalar LAPW1 control even when LAPWSO produced the final vectors."""
    from pathlib import Path
    from dmft2_step import entries

    struct = Path(case + '.struct').resolve()
    for name in dict.fromkeys(('lapw1' + spin + '.def', 'lapw1.def')):
        definition = Path(name)
        if definition.is_file():
            units = entries(definition.read_text())
            if 5 in units and 20 in units and Path(units[20]).resolve() == struct:
                return units[5]
    # Older and WIEN parallel cases may have no master LAPW1 definition.
    control = case + '.in1c'
    return control if os.path.isfile(control) and os.path.getsize(control) else case + '.in1'


def PrepareDefinitionFile_dmft2(idmf, mode, case, cixs, updn, dnup, so, para, scratch, cmplx='', m_ext=''):

    IND_CDOS = 500
    IND_S = 80

    # Unit 3 retains its historical role as the complex-vector probe.
    band_input = scalar_band_input(case, updn)
    fdef = open('dmft'+idmf+'.def', 'w')
    if so=='so':
        sodum = 'dum'
    else:
        sodum=dnup

    updn_m_ext = updn+m_ext
    if m_ext and updn and m_ext==updn:  # if both are set to ither up or dn
        updn_m_ext = m_ext              # we should not repeat
    idmf_updn = idmf+updn
    if idmf[-2:]==updn:
        idmf_updn = idmf
        
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 2, "'"+case+".indmf"+idmf+"'",    "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 3, "'"+case+".in1c"+"'",          "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 4, "'"+case+".inso"+"'",          "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 5, "'"+case+".in2"+cmplx+"'",     "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 6, "'"+case+".outputdmf"+idmf_updn+"'","'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 7, "'"+case+'.indmfl'+m_ext+"'",        "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 8, "'"+case+".clmval"+updn_m_ext+"'",   "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 9, "'"+scratch+"/"+case+".vector"+so+updn+para+"'", "'old'","'unformatted'",9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (10, "'"+scratch+"/"+case+".vector"+so+dnup+para+"'", "'unknown'","'unformatted'",9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (12, "'"+case+".norm"+so+"'",       "'unknown'", "'formatted'",0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (13, "'"+case+".recprlist"+"'",     "'unknown'", "'formatted'", 9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (14, "'"+case+".kgen"+"'",          "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (15, "'"+scratch+"/"+case+".bnds"+m_ext+"'",    "'unknown'","'unformatted'",0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (18, "'"+case+".vsp"+updn+"'",      "'old'",     "'formatted'",0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (20, "'"+case+".struct"+"'",        "'old'",     "'formatted'",0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (21, "'"+case+".scf2"+updn_m_ext+"'",     "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (22, "'"+case+".rotlm"+"'",         "'unknown'", "'formatted'",0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (IND_CDOS, "'"+case+".cdos3"+m_ext+"'",           "'unknown'", "'formatted'",0), file=fdef)    
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (29, "'"+case+".energy"+sodum+"'",  "'unknown'", "'formatted'",0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (30, "'"+case+".energy"+so+updn+para+"'","'old'", "'formatted'",0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (31, "'"+case+".energy"+so+dnup+para+"'","'unknown'", "'formatted'",0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (9902, "'"+case+".nsh"+updn+"'","'unknown'", "'unformatted'",0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (9919, "'"+case+".vns"+updn+"'","'unknown'", "'formatted'",0), file=fdef)
    
    print(f"9901, '{band_input}', 'old', 'formatted', 0", file=fdef)

    # Appending to the def file for correlated atoms
    # for each correlated (atom,l)-block one file
    for c in cixs:
        print("%3d, %-15s, %-10s, %-13s, %-4d" % (IND_S+c, "'"+'sig.inp'+str(c)+m_ext+"'","'old'","'formatted'",0), file=fdef) # self-energy for correlated
    fdef.close()

def PrepareDefinitionFile_lapw1(widmf, case, updn, para, scratch, band, cmplx):
    fdef = open(widmf+updn+'.def', 'w')
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 4, "'"+case+".klist"+band+"'",              "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 5, "'"+case+".in1"+cmplx+"'",               "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 6, "'"+case+".output1"+updn+"'",            "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (10, "'"+scratch+"/"+case+".vector"+updn+para+"'","'unknown'", "'unformatted'",9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (11, "'"+case+".energy"+updn+para+"'",        "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (18, "'"+case+".vsp"+updn+"'",                "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (19, "'"+case+".vns"+updn+"'",                "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (20, "'"+case+".struct"+"'",                  "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (21, "'"+case+".scf1"+updn+"'",               "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (55, "'"+case+".vec"+"'",                     "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (71, "'"+case+".nsh"+updn+"'",                "'unknown'", "'unformatted'", 0), file=fdef)
    #print >> fdef, "%3d, %-15s, %-10s, %-13s, %-4d" % (71, "'"+case+".nsh"+updn+"'",                "'unknown'", "'formatted'", 0)
    #print >> fdef, "%3d, %-15s, %-10s, %-13s, %-4d" % (200,"'"+scratch+"/"+case+".storeHinv"+updn+"'",  "'replace'", "'unformatted'", 9000)
    writehs=False
    nmr=False
    if writehs:
        print("%3d, %-15s, %-10s, %-13s, %-4d" % (12, "'"+scratch+"/"+case+".ham"+"'",         "'unknown'", "'unformatted'", 0), file=fdef)
    if nmr:
        print("%3d, %-15s, %-10s, %-13s, %-4d" % (3,  "'"+case+".qvec"+"'",                "'unknown'", "'formatted'", 0), file=fdef)
    fdef.close()
    
def PrepareDefinitionFile_lapwso(widmf, case, para, scratch, cmplx, updn='',orb=False):
    fdef = open(widmf+updn+'.def', 'w')
    dnup=''
    if (updn=='up'): dnup='dn'
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 4, "'"+case+".in1"+cmplx+"'",                   "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 5, "'"+case+".inso'",                           "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 6, "'"+case+".outputso'",                       "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 8, "'"+case+".scfso'",                          "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % ( 9, "'"+scratch+"/"+case+".vector"+dnup+para+"'","'unknown'", "'unformatted'",9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (10, "'"+scratch+"/"+case+".vectorup"+para+"'",   "'unknown'", "'unformatted'",9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (18, "'"+case+".vsp"+dnup+"'",                    "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (19, "'"+case+".vspup'",                          "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (20, "'"+case+".struct"+"'",                      "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (22, "'"+case+".vns"+dnup+"'",                    "'old'",     "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (23, "'"+case+".vnsup'",                          "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (41, "'"+scratch+"/"+case+".vectorsodn"+para+"'",   "'unknown'", "'unformatted'",9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (42, "'"+scratch+"/"+case+".vectorso"+updn+para+"'","'unknown'", "'unformatted'",9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (45, "'"+case+".normsodn'",                       "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (46, "'"+case+".normsoup'",                       "'unknown'", "'formatted'", 0), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (51, "'"+case+".energysodn"+para+"'",             "'unknown'", "'formatted'", 9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (52, "'"+case+".energyso"+updn+para+"'",          "'unknown'", "'formatted'", 9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (53, "'"+case+".energydum'",                      "'unknown'", "'formatted'", 9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (54, "'"+case+".energy"+dnup+para+"'",            "'unknown'", "'formatted'", 9000), file=fdef)
    print("%3d, %-15s, %-10s, %-13s, %-4d" % (55, "'"+case+".energyup"+para+"'",               "'unknown'", "'formatted'", 9000), file=fdef)
    if (orb):
        print("%3d, %-15s, %-10s, %-13s, %-4d" % (11, "'"+case+".vorbdn'",                     "'unknown'", "'formatted'", 0), file=fdef)
        print("%3d, %-15s, %-10s, %-13s, %-4d" % (12, "'"+case+".vorbup'",                     "'unknown'", "'formatted'", 0), file=fdef)
        print("%3d, %-15s, %-10s, %-13s, %-4d" % (13, "'"+case+".vorbdu'",                     "'unknown'", "'formatted'", 0), file=fdef)


def PrepareInFile(idmf, mode, case, updn, nsymop=0, recomputeEF=None, mixEF=1.0, WL=None,Temperature=None, Q_ETOT=False, Hermitian=''):
    if Q_ETOT:
        Q_ETOT_ = '.T.'
    else:
        Q_ETOT_ = '.F.'
    fdin = open(case+'.indmf'+idmf, 'w')
    ## Looking for the chemical potential
    (EF, NOE) = FindChemicalPotential(case, updn)

    print('#-------------- mode and the current chemical potential --------------------', file=fdin)
    if recomputeEF is not None:
        print(mode, EF, recomputeEF, mixEF, Q_ETOT_, Temperature, '        #  mode, EF, recomputeEF, mixing-EF, Temperature', file=fdin)
        if (recomputeEF>1):
            print(WL, '       # frequency range where to look for a pole', file=fdin)
    else:
        print(mode, EF, nsymop, '        #  mode, EF, nsymop', file=fdin)
        if (Hermitian):
            print(Hermitian, '# Forcing Hermitian Hamiltonian', file=fdin)
    fdin.close()

def checkSigmas(cixs, sig='sig.inp'):
    """ Checks that all self-energies exist and have enough columns
    """
    for c in cixs:
        sigfile = sig+str(c)
        fs = open(sigfile, 'r')
        data = next(fs).split()
        m = re.match(r'\s*#',data[0])
        if m is not None:            # We found comment in first line
            data = next(fs).split() # Need to read next line
        if len(data)<3: #1+2*SigSize[c]:
            print('ERROR: Self-energy file', sigfile, 'does not have enough columns!')
            print('ERROR: Required number of independent components is', SigSize[c], 'which requires', 1+2*SigSize[c], 'columns. Found', len(data))
            print('ERROR: You can continue to run the code, but the ouput is likely wrong!')



def split_command(root,nom,ntail,extension,tail_tol):
    cmd = [sys.executable,os.path.join(root,'ssplit.py'),'-t',str(ntail)]
    if nom is not None:
        cmd += ['-n',str(nom)]
    if extension:
        cmd += ['-l',extension]
    if tail_tol is not None:
        cmd += ['--tail-tol',str(tail_tol)]
    return cmd

def runExternal(widmf, ROOT, MPI, nom, ntail, dmft_exe='dmft', m_ext='',performSplit=True, response_config=None, no_response=False, tail_tol=None, case=None, w2k_steps=()):
    "Runs external executable"
    if performSplit:
        cmd = split_command(ROOT,nom,ntail,m_ext,tail_tol)
        print('..... running:', ' '.join(cmd))
        subprocess.check_call(cmd)

    deffile = widmf+m_ext+'.def'
    if dmft_exe == 'dmft2':
        # The same prepared executor is used by run_dmft. Input generation
        # and sigma splitting remain the responsibility of this caller.
        import dmft2_step
        return dmft2_step.execute(case, ROOT, MPI, deffile,
                                 config_path=response_config, disabled=no_response, w2k_steps=w2k_steps)
    
    if MPI: # In parallel mode needs to copy the executable to the current directory
        shutil.copy(ROOT+'/'+dmft_exe, os.getcwd() )
        exe = MPI + ' ./'+dmft_exe
    else:
        exe = ROOT+'/'+dmft_exe

    cmd = exe + ' ' + deffile
    name_exe = os.path.split(exe)[1]
    print(name_exe.upper(),'..... running:', cmd)
    if widmf.startswith('lapw'):
        # Preserve the site's MPI shell command, including launcher options.
        run_command(['/bin/sh', '-c', cmd], legacy_error=widmf + m_ext + '.error')
    else:
        subprocess.call(cmd, bufsize=1, shell=True)


def prepSigs(nom,aom,bom,ROOT,m_ext,band,cixs):
        from numpy import array, linspace, loadtxt, savetxt
        from scipy import interpolate
        cmd = ROOT+'/ssplit.py '
        if len(m_ext)>0: cmd += ' -l '+m_ext
        print('..... running:', cmd)
        subprocess.call(cmd, bufsize = 1, shell=True) 
        if band:
            # Interpolates sigmas on equidistant mesh!
            eq_om = linspace(aom, bom, nom)  # Equidistant mesh
            for c in cixs:
                fname = 'sig.inp'+str(c)+m_ext
                data = loadtxt(fname).T
                data1 = [eq_om] + [interpolate.UnivariateSpline(data[0], data[i], s=0)(eq_om) for i in range(1,len(data))]
                savetxt(fname+'_band', array(data1).T )
            
            
def command_parser():
    usage = """usage: %prog [ options ] mode
    
    lapw0, lapw2 -- DFT potential and valence density (use lapw0 --help or lapw2 --help)
    lapw1, lapwso -- scalar and spin-orbit band steps
    Executes one of the dmft steps (dmft0|dmft1|dmft2|mu|dmftp|dmftu):
      dmft0  -- computes all complex frequency dependent eigenvalues. Stores them in 'eigenvalues.dat'
      dmft1  -- computes local green's function (case.gc?), hybridization (case.dlt?) and impurity levels (case.Eimp?)
      dmft2  -- computes the valence LDA+DMFT charge
      mu     -- using eigenvalues computed by dmft0 recomptes the chemical potential
      dmftp  -- prepares the data for the plot of A(k,omega)
      dmftu  -- prints out the DMFT transformation needed by other programs, such as optics.
      --p option for paralllel execution
    """
    
    parser = optparse.OptionParser(usage)
    parser.add_option("--edmft", "--emdft", dest="edmft", action="store_true", default=False,
                      help="use the internal DFT implementation (already the default for lapw1 and lapwso)")
    parser.add_option("--w2k", action="store_true", default=False,
                      help="use the patched WIEN2k reference exporters for dmft2 response")
    parser.add_option("-f", "--case", dest="case_name", help="WIEN2k case name")
    parser.add_option("--so",             dest="so",       action='store_true', default=False, help="switches on spin-orbit coupling")
    parser.add_option("--up",             dest="up",       action='store_true', default=False, help="magnetic LDA calculation with vector-up first")
    parser.add_option("--dn",             dest="dn",       action='store_true', default=False, help="magnetic LDA calculation with vector-dn first")
    parser.add_option("-p",               dest="para",     action='store_true', default=False, help="turns on parallel mode")
    parser.add_option("-c",               dest="c",        action='store_true', default=False, help="complex version")
    parser.add_option("-d",               dest="def_only", action='store_true', default=False, help="prepared only def and input files, but do not run")
    parser.add_option("-b", "--band",     dest="_band",    action="store_true", default=False, help="use case.klist_band instead of case.klist")
    parser.add_option("-g", "--no_group", dest="_no_group",action="store_true", default=False, help="not use symmetry operations nsymop when writing out projector.")
    parser.add_option("-m",               dest="recomputeEF", type="int", default=1, help="Recompute EF in dmft2 step [0|1|2]")
    parser.add_option("-n", "--nom",      dest="nom",      type="int", default=None, help="Number of matsubara points in log mesh before the tail")
    parser.add_option("-t", "--tail",     dest="ntail",    default="30", help="Logarithmic tail count or auto")
    parser.add_option("--tail-tol",type="float",default=None,help="Relative probe tolerance for an automatic Matsubara mesh")
    parser.add_option("-v", "--verbose",  dest="verbose",  action="store_true", default=False, help="print verbose messages to stdout")
    parser.add_option("-l", "--lext",     dest="m_ext",    default='',   help="For magnetic calculation, it can be 'dn'.")
    parser.add_option("-x", "--mixEF",    dest="mixEF",    default=1.0,  help="Chemical potential can be mixed with mixEF<1.0")
    parser.add_option("-w", "--WL",       dest="WL",       default=1.0,  help="If recomputeEF=2, pole is searched in the interval [-WL,WL]")
    parser.add_option("-u", "--mode",     dest="mode",     default='c',  help="Mode for dmft2 or dmftgk. For dmft2: {'c':charge} or {'m':Ef only} for dmftgk {'e':eigenvalues} or {'g':greens func}")
    parser.add_option("-q", "--q_etot",   dest="Q_ETOT",   type="int", default=1, help="Compute total energy of free energy in dmft2 [0|1]")
    parser.add_option("--hermitian",      dest="herm",     action="store_true", default=False, help="make Hamiltonian matrix hermitian, i.e., like neglecting scattering rate")
    parser.add_option("--hermitianw",     dest="hermw",    action="store_true", default=False, help="make Hamiltonian matrix hermitian and create a new vector file for irreps")
    parser.add_option("--broad",          dest="broad",    default=0.0025, help="broadening for dmftgk. default 0.0025/13.6058")
    parser.add_option("--execute-only", action="store_true", default=False,
                      help="dmft2: execute existing DEF/input/split sigma files without preparing them")
    parser.add_option("--response-config", default=None,
                      help="optional dmft2 response overrides (default: case.stress_response.json); "
                           "response MPI otherwise inherits mpi_prefix.dat2 or mpi_prefix.dat")
    parser.add_option("--no-response", action="store_true", default=False,
                      help="dmft2: suppress response for this standalone execution")
    return parser


def run_lapw1(options, w2k, dmfe, cmplx, para, updn):
    band = '_band' if options._band else ''
    if para:
        print('Parallel vector/energy files written.')
    PrepareDefinitionFile_lapw1('lapw1', w2k.case, updn, para, w2k.SCRATCH, band, cmplx)
    if not options.def_only:
        suffix = '' if options.m_ext else updn
        runExternal('lapw1'+suffix, dmfe.ROOT, dmfe.MPI2, None, None,
                    'lapw1'+cmplx, options.m_ext, False)


def run_lapwso(options, w2k, dmfe, cmplx, para):
    if para:
        print('Parallel vector/energy files written.')
    PrepareDefinitionFile_lapwso('lapwso', w2k.case, para, w2k.SCRATCH, cmplx)
    if not options.def_only:
        runExternal('lapwso', dmfe.ROOT, dmfe.MPI2, None, None, 'lapwso', options.m_ext, False)


def run_dmft_step(step, options, w2k, dmfe, cmplx, para, updn):
    import dmft2_step
    import indmffile

    dnup = 'up' if options.dn else 'dn'
    Herm = 'HW' if options.hermw else ('H' if options.herm else '')
    so = ''
    if not options.so and has_spin_orbit(w2k.case):
        print('Found '+w2k.case+'.inso, using spin-orbit bands.')
        options.so = True

    if options.so:
        so = 'so'
        cmplx = 'c'
    
    if options.execute_only:
        # Do not call PrepareInFile, PrepareDefinitionFile, or ssplit here.
        # This is the path for inputs edited after x_dmft.py -d dmft2.
        dmft2_step.execute(w2k.case, dmfe.ROOT, dmfe.MPI2,
                           'dmft2'+options.m_ext+'.def',
                           config_path=options.response_config,
                           disabled=options.no_response, w2k_steps=('lapw0', 'lapw1') if options.w2k else ())
        return

    # Processing 'case.indmfl' file
    inl = indmffile.Indmfl(w2k.case) # case.indmfl file
    inl.read()                       # case.indmfl read
    cixs = list(inl.siginds.keys())        # all columns for cix

    print('case=', w2k.case)
    #print 'c=', cmplx
    #print 'scratch=', w2k.SCRATCH
    print('root=', dmfe.ROOT)
    print('cixs=', cixs)
    #print 'def_only=', options.def_only
    
    if step == 'dmft0':
        idmf = '0'
        mode = 'e'               # mode for computing eigenvalues
        
        PrepareDefinitionFile_dmft1(idmf, mode, w2k.case, cixs, updn, dnup, so, para, w2k.SCRATCH, cmplx)
        PrepareInFile(idmf, mode, w2k.case, updn, 1, Hermitian=Herm)

        if not options.def_only:
            #checkSigmas(cixs)
            runExternal('dmft'+idmf, dmfe.ROOT, dmfe.MPI2, options.nom, options.ntail, 'dmft',tail_tol=options.tail_tol)
            
    elif step == 'dmft1':
        idmf = '1'
        mode = 'g'               # mode for computing eigenvalues
        #__updn = '' if options.m_ext else updn  # if m_ext adds up/dn then updn should not. Otherwise it should.... maybe you can find a better solution.
        #dn = options.m_ext+__updn
        PrepareDefinitionFile_dmft1(idmf+options.m_ext, mode, w2k.case, cixs, updn, dnup, so, para, w2k.SCRATCH, cmplx, '', options.m_ext)
        PrepareInFile(idmf+options.m_ext, mode, w2k.case, updn, Hermitian=Herm)

        if not options.def_only:
            #checkSigmas(cixs)
            runExternal('dmft'+idmf, dmfe.ROOT, dmfe.MPI2, options.nom, options.ntail, 'dmft', options.m_ext,tail_tol=options.tail_tol)
            
    elif step == 'dmft2':
        idmf = '2'
        #mode = 'c'
        mode = options.mode
        Temperature = getTemperature()
        
        PrepareDefinitionFile_dmft2(idmf+options.m_ext, mode, w2k.case, cixs, updn, dnup, so, para, w2k.SCRATCH, cmplx, options.m_ext)
        PrepareInFile(idmf+options.m_ext, mode, w2k.case, updn, 0, options.recomputeEF, options.mixEF, options.WL,Temperature,options.Q_ETOT)

        if not options.def_only:
            # A requested total response owns the two-spin measurement. Prepare
            # and split the companion here, where ordinary input generation is
            # already authorized. --execute-only deliberately never does this.
            if (not options.m_ext and mode == 'c' and
                os.path.isfile(w2k.case+'.indmfldn') and os.path.getsize(w2k.case+'.indmfldn') > 0 and
                dmft2_step.request(w2k.case, 'dmft2.def', options.response_config, options.no_response)['enabled']):
                down = indmffile.Indmfl(w2k.case, 'indmfldn')
                down.read()
                PrepareDefinitionFile_dmft2('2dn', mode, w2k.case, list(down.siginds.keys()), updn, dnup, so, para, w2k.SCRATCH, cmplx, 'dn')
                PrepareInFile('2dn', mode, w2k.case, updn, 0, 0, options.mixEF, options.WL, Temperature, options.Q_ETOT)
                subprocess.check_call(split_command(dmfe.ROOT,options.nom,options.ntail,'dn',options.tail_tol))
            runExternal('dmft'+idmf, dmfe.ROOT, dmfe.MPI2, options.nom, options.ntail, 'dmft2', options.m_ext, response_config=options.response_config, no_response=options.no_response,tail_tol=options.tail_tol,case=w2k.case,
                        w2k_steps=('lapw0', 'lapw1') if options.w2k else ())
            
    elif step == 'dmftu':
        idmf = 'u'
        mode = 'u'
        k_band = ''
        nsymop=0
        if (options._band): 
            k_band = '_band'
            nsymop = 1
        if (options._no_group):
            nsymop = 1
            
        PrepareDefinitionFile_dmft1(idmf, mode, w2k.case, cixs, updn, dnup, so, para, w2k.SCRATCH, cmplx, k_band)
        PrepareInFile(idmf, mode, w2k.case, updn, nsymop)
        if not options.def_only:
            runExternal('dmft'+idmf, dmfe.ROOT, dmfe.MPI2, options.nom, options.ntail, 'dmft',tail_tol=options.tail_tol)
        
    elif step == 'mu':
        import chemicalP as c_p
        from scipy import optimize
        gammamu, sdmu, mix_mu, com = 1e-14, 0.1, 1.0, 0
        # See if working on imaginary or real axis
        matsubara = CheckMatsubara(w2k.case+'.indmfl')
        
        # The previous DMFT chemical potential
        (EF, NOE) = FindChemicalPotential(w2k.case, updn)

        if (not options.so) and (not options.up) and (not options.dn): NOE/=2. # spin-up and spin-down equivalent. Only 1/2 of all bands is stored and computed
        
        wupdn=['']
        if updn: wupdn = ['-up', '-dn']
        
        valC=[]
        for iupd,upd in enumerate(wupdn):
            # reading eigenvectors
            (Ek, omega, wkp, nbands, nemin) = c_p.ReadEigenvals('eigvals.dat'+upd, matsubara, gammamu)
            
            # find roughly where the chemical potential is
            valC.append( c_p.ValCharge(matsubara, wkp, omega, Ek, nemin, nbands, com) )
            
        (mu0, mu1) = c_p.FindSignChange(c_p.ChargeDiff, EF, sdmu, sys.stdout, args=(valC, NOE))
        
        # find precise chemical potential
        mu_new = optimize.brentq(c_p.ChargeDiff, mu0, mu1, args=(valC, NOE))
        
        # difference in mu
        dmu = mu_new - EF
        # mixing for the chemical potential
        mu = EF*(1-mix_mu) + mix_mu*mu_new
        print('New chemical potential found at ', dmu, ' -> Chemical potential becomes ', mu)
        fc = open('EF.dat','w')
        print(mu_new, file=fc)
        fc.close()
        
    elif step == 'dmftp':
        from numpy import array, linspace
        from scipy import interpolate
        idmf = 'p'
        mode = 'p'               # mode for computing eigenvalues

        PrepareInFile(idmf+options.m_ext, mode, w2k.case, updn,1, Hermitian=Herm)
        PrepareDefinitionFile_dmft1(idmf+options.m_ext, mode, w2k.case, cixs, updn, dnup, so, para, w2k.SCRATCH, cmplx, '_band', options.m_ext)

        nom = inl.om_npts 
        aom = inl.om_emin  
        bom = inl.om_emax  

        cmd = dmfe.ROOT+'/ssplit.py '
        if len(options.m_ext)>0: cmd += ' -l '+options.m_ext

        print('..... running:', cmd)
        subprocess.call(cmd, bufsize = 1, shell=True) 
        
        eq_om = linspace(inl.om_emin, inl.om_emax, inl.om_npts)  # Equidistant mesh
        #print 'eq_om=', eq_om
        
        # Interpolates sigmas on equidistant mesh!
        for c in cixs:
            fsig = open('sig.inp'+str(c)+options.m_ext, 'r')
            data = fsig.readlines()
            fsig.close()
            om0 =[]
            sig0=[]
            for line in data:
                dd = list(map(float,line.partition('#')[0].split()))
                om0.append( dd[0] )
                sig0.append( dd[1:] )
            sig0=array(sig0).transpose()

            sig1=[]
            for i in range(len(sig0)):
                fs = interpolate.UnivariateSpline(om0, sig0[i],s=0)
                sig1.append( fs(eq_om) )
                #print 'sig1=', sig1
                #tck = interpolate.splrep(om0, sig0[i])
                #sig1.append( interpolate.splev(eq_om, tck) )
            sig1 = array(sig1).transpose()
            
            osig = open('sig.inp'+str(c)+options.m_ext+'_band', 'w')
            for i in range(len(eq_om)):
                print('%15.8f  ' % eq_om[i], ('%15.8f '*len(sig1[i])) % tuple(sig1[i]), file=osig)
            osig.close()

        if not options.def_only:
            runExternal('dmft'+idmf, dmfe.ROOT, dmfe.MPI2, options.nom, options.ntail, 'dmft',options.m_ext,False,tail_tol=options.tail_tol)

        ####
    elif step == 'dmftgk':
        import gwienfile as gw
        energy_file = w2k.case+".energy"+so+options.m_ext
        k_band = ''
        if os.path.isfile(w2k.case+'.klist_band'):
            nat = gw.get_nat(w2k.case)
            (klist, wgh, hsrws) = gw.Read_energy_file(energy_file, nat, sys.stdout, give_kname=False, give_bands=False, Extended=False)
            with open(w2k.case+'.klist_band', 'r') as fi:
                num_lines = sum(1 for line in fi)
            nkp = num_lines-1 # number of k-points in klist_band
            if nkp==len(klist): # if klist contains the same numnber of k-points as energy file, likely band calculation
                k_band = '_band'

        mode= 'e' if (options.mode=='c' or options.mode=='e') else 'g'
        nsymop=1 if (mode=='e' or options._band or options._no_group) else 0
        #### dmftu
        PrepareDefinitionFile_dmft1('u', 'u', w2k.case, cixs, updn, dnup, so, para, w2k.SCRATCH, cmplx, k_band)
        PrepareInFile('u', 'u', w2k.case, updn, nsymop)
        runExternal('dmftu', dmfe.ROOT, dmfe.MPI2, options.nom, options.ntail, 'dmft',tail_tol=options.tail_tol)
        #### prepare sigmas
        prepSigs(inl.om_npts, inl.om_emin, inl.om_emax, dmfe.ROOT, options.m_ext, k_band, cixs)
        fsigmas = ' '.join(['sig.inp'+str(c)+options.m_ext+k_band for c in cixs])
        #### real or imaginary
        matsubara = CheckMatsubara(w2k.case+'.indmfl')
        cut_extra_energy_range = 1.5
        
        inpstr=mode+"""                   # mode [g/e]: compute [Gk(om) / eigenvalues & eigenvectors]
"""+str(matsubara)+"""                   # matsubara
"""+energy_file+"""         # LDA-energy-file, case.energy(so)(updn)
"""+w2k.case+""".klist"""+k_band+"""     # k-list
"""+w2k.case+""".rotlm          # for reciprocal vectors
Udmft.0             # filename for projector
"""+str(options.broad)+"""              # gamma for non-correlated
"""+str(options.broad)+"""              # gammac for correlated
"""+fsigmas+"""  # self-energy name, sig.inp(x)
"""
        if mode=='e':
            inpstr+="""eigenvalues.dat     # eigenvalues
UR.dat              # right eigenvector in orbital basis
UL.dat              # left eigenvector in orbital basis
"""+str(inl.om_emin-cut_extra_energy_range)+"""                # emin for printed eigenvalues
"""+str(inl.om_emax+cut_extra_energy_range)+"""                 # emax for printed eigenvalues
"""
        else:
            fGk = ' '.join(['G_k'+str(c)+options.m_ext for c in cixs])
            fGl = ' '.join(['G_loc'+str(c)+options.m_ext for c in cixs])
            fgl = ' '.join(['gloc'+str(c)+options.m_ext for c in cixs])
            inpstr+=fGk+""" # output greens function
"""+fGl+"""    # output local greens function 
"""+fgl+"""    # # output diagonal local greens function
"""
        
        infile='dmftgke.in'
        with open(infile, 'w') as fi:
            print(inpstr, file=fi)
        name_exe='dmftgk'
        cmd = dmfe.MPI2+' '+dmfe.ROOT+'/'+name_exe+' '+infile
        print(name_exe.upper(),'..... running:', cmd)

        subprocess.call(cmd, bufsize = 1, shell=True)  # line-buffered
    else:
        print('not yet implemented!')


if __name__ == '__main__':
    try:
        main(sys.argv[1:])
    except (Exception, SystemExit, KeyboardInterrupt) as error:
        step, flags = parse_step(sys.argv[1:], command_parser())
        if step in ('lapw0', 'lapw1', 'lapwso', 'lapw2'):
            sys.exit(report_failure(step, failure_case(flags), error))
        if isinstance(error, subprocess.CalledProcessError):
            sys.exit(error.returncode or 1)
        if isinstance(error, (ValueError, OSError)):
            sys.exit(str(error))
        raise
