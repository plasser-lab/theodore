"""
Analysis routines in the context of NICS (nucleus independent chemical shift)
calculations.

Author: Felix Plasser
Date: Nov. 2020
"""

import numpy
from theodore import units

# Input


# Output

class NICS_parser:
    """
    Parse and visualise NICS calculations.
    """
    def __init__(self, logfile=None):
        self.NICS_data = []
        self.mol_ind = 0
        if not logfile is None:
            self.read(logfile)

    def read(self, logfile):
        """
        Read data from quantum chemistry log file.
        """
        raise NotImplementedError

    def print_data(self, outfile='NICS.txt'):
        with open(outfile, 'w') as f:
            f.write(self.NICS_data[0].get_header())
            for point in self.NICS_data:
                f.write(point.get_data())

    def vmd_tensors(self, filen='VIST.vmd', vlist=None, scale=1., plot_all=False, lab_min=1000.):
        """
        Draw VMD tensors for all the NICS values parsed.
        filen - name of output file
        vlist - list of dummy atoms to consider
        scale - scale factor for dumb bells
        """
        af = open(filen, 'a')
        self.af = af
        af.write(\
"""axes location Off
display projection Orthographic
display depthcue off
color Display Background white
menu graphics on
mol modstyle 0 %i Licorice 0.100000 30.000000 30.000000
# Uncomment to hide hydrogens
# mol modselect 0 %i not element H

# Use this for rings
mol addrep %i
mol modstyle 1 %i PaperChain 0.050000 10.000000
mol modmaterial 1 %i Glass3
draw delete all

"""%(self.mol_ind, self.mol_ind, self.mol_ind, self.mol_ind, self.mol_ind))

        for ipoint, point in enumerate(self.NICS_data):
            if vlist is None or ipoint in vlist:
                point.vmd_tensor(af, scale=scale, lab_min=lab_min)
                if plot_all:
                    af.write("render TachyonInternal P%i.tga\n"%ipoint)
                    af.write("draw delete all\n")
                af.write("\n")

        af.close()
        print("VMD input appended to %s"%af.name)
        self.mol_ind += 1

class NICS_point:
    """
    Container for NICS data for each individual ghost atom.
    """
    def __init__(self, x, y, z):
        self.x = x
        self.y = y
        self.z = z
        self.orig = numpy.array([x, y, z], float)
        self.NICS_iso = None
        self.NICS_tensor = None
        self.evals = None
        self.coor = None

    def __str__(self):
        """
        Print the NICS values using the usual convention that their sign is
        reversed with respect to the shielding tensor.
        """
        outstr = "NICS value at (% .5f, % .5f, % .5f)"%(self.x, self.y, self.z)
        if not self.NICS_iso is None:
            outstr += ": % 6.2f"%(-self.NICS_iso)
        if not self.evals is None:
            outstr += " = ( % 6.2f %+6.2f %+6.2f )/3"%(-self.evals[0], -self.evals[1], -self.evals[2])
        return outstr

    def set_iso(self, NICS_iso):
        """
        Set isotropic NICS value.
        """
        self.NICS_iso = NICS_iso

    def set_tensor(self, NICS_tensor):
        """
        Set NICS tensor.
        """
        self.NICS_tensor = numpy.array(NICS_tensor, float)

    def get_data(self):
        """
        Return data as formatted string.
        """
        outstr = "% 11.7f % 11.7f % 11.7f"%(self.x, self.y, self.z)
        if not self.NICS_iso is None:
            outstr += " % 9.5f"%self.NICS_iso
        if not self.NICS_tensor is None:
            for val in self.NICS_tensor.flatten():
                outstr += " % 9.5f"%val

        return outstr + '\n'

    def get_header(self):
        """
        Return header for output.
        """
        outstr = "%9s  %9s  %9s "%('x', 'y', 'z')
        if not self.NICS_iso is None:
            outstr += "      sigma   "
        if not self.NICS_tensor is None:
            outstr += "   s_XX     s_YX      s_ZX       s_XY      s_YY      s_ZY     s_XZ       s_YZ      s_ZZ"
        return outstr + '\n'

    def diag(self, rightEV=True):
        """
        Diagonalise the NICS tensor.
        """
        # Compute left or right eigenvectors
        if rightEV:
            (evals, coor) = numpy.linalg.eig(self.NICS_tensor)
        else:
            (evals, coor) = numpy.linalg.eig(self.NICS_tensor.T)

        if not numpy.isreal(evals).all():
            # If there are complex eigenvalues, then these have to be transformed
            #   Form linear combinations of the associated eigenvectors to get a 2-dim irrep
            print("""
*** WARNING: Transforming complex eigenvectors of NICS tensor
      into a real representation""")
            print("NICS Tensor")
            print(self.NICS_tensor)
            print("Eigenvalues")
            print(evals)
            print("Eigenvectors")
            print(coor)

            compl_inds = []
            real_inds  = []
            for i in range(3):
                if numpy.isreal(evals[i]):
                    real_inds.append(i)
                else:
                    compl_inds.append(i)
            assert(len(compl_inds)==2)
            assert(numpy.conj(evals[compl_inds[0]]) == evals[compl_inds[1]])

            # Use the real and imaginary parts of the complex-conjugate eigenvectors
            #    to create an invariant subspace
            coor_new = numpy.zeros([3,3])
            coor_new[:, real_inds[0]]  = numpy.real(coor[:, real_inds[0]])
            #coor_new[:, real_inds[0]] /= numpy.linalg.norm(coor_new[:, real_inds[0]]) # already unit "length"

            coor_new[:, compl_inds[0]] = numpy.real(coor[:, compl_inds[0]])
            coor_new[:, compl_inds[0]] /= numpy.linalg.norm(coor_new[:, compl_inds[0]])

            coor_new[:, compl_inds[1]] = numpy.imag(coor[:, compl_inds[0]])
            coor_new[:, compl_inds[1]] /= numpy.linalg.norm(coor_new[:, compl_inds[1]])
            self.coor = coor_new

            print("Real transformation matrix")
            print(self.coor)
            print("Transformed NICS tensor (should be block-diagonal\n with real parts of EVs in diagonal)")
            tmp = numpy.dot(numpy.dot(numpy.linalg.inv(self.coor), self.NICS_tensor), self.coor)
            print(tmp)
            self.evals = numpy.real(evals)
            print("EVs: ", self.evals, "=", numpy.diag(tmp))
        else:
            self.evals = evals
            self.coor  = coor

    # VMD part - maybe this should be moved into a separate library
    def vmd_tensor(self, af, scale=1., lab_min=1000.):
        """
        Create a graphical representation of the NICS tensor to be plotted in VMD.
        scale - scale for drawing tensors
        lab_min - minimal value (in ppm) for drawing labels
        """
        self.af = af

        for mu in range(3):
            # The eigenvector is in a column
            #print("A v", mu)
            # Check if the eigenvectors are correct -> yes
              # Av = numpy.dot(self.NICS_tensor, coor[:, mu])
              # print(coor[:, mu], Av, Av / evals[mu])
            #print("Abs")
            #print(abs(coor[:, mu]))

            evmu = self.evals[mu]
            if self.vmd_color(evmu, eps=1.):
                vec = scale * 0.3 * abs(evmu)**.5 * self.coor[:, mu]
                stick = scale * 0.1
                rad = max(scale * 0.03 * abs(evmu)**.5, 0.5 * stick)
                if abs(evmu) >= lab_min:
                    self.plot_quad_comp(self.orig, vec, rad, stick, evmu)
                else:
                    self.plot_quad_comp(self.orig, vec, rad, stick)
                #self.plot_quad_cone(fac, self.orig, coor[:, mu], 0.5 * fac)

    def plot_quad_comp(self, orig, vec, rad, stick=0.1, lab=None):
        """
        Plot component of quadrupole moment.
        """
        self.af.write('draw cylinder ')
        self.vmd_coors(orig - vec)
        self.vmd_coors(orig + vec)
        self.af.write('radius % .3f\n'%stick)

        self.af.write('draw sphere ')
        self.vmd_coors(orig + vec)
        self.af.write('radius % .3f\n'%(2*rad))

        self.af.write('draw sphere ')
        self.vmd_coors(orig - vec)
        self.af.write('radius % .3f\n'%(2*rad))

        if not lab is None:
            self.af.write('draw text ')
            self.vmd_coors(orig + vec * 0.7)
            self.af.write('" % .1f"\n'%lab)

    def plot_quad_cone(self, fac, orig, vec, rad):
        """
        Plot component of quadrupole moment as cone.
        """
        self.af.write('draw cone ')
        self.vmd_coors(orig - fac*vec)
        self.vmd_coors(orig)
        self.af.write('radius % .3f\n'%rad)

        self.af.write('draw cone ')
        self.vmd_coors(orig + fac*vec)
        self.vmd_coors(orig)
        self.af.write('radius % .3f\n'%rad)

    def vmd_coors(self, coor):
        self.af.write('{% .3f % .3f % .3f} '%(coor[0], coor[1], coor[2]))

    def vmd_color(self, val, eps=1.e-3):
        if abs(val) < eps:
            return False
        elif val > 0.0:
            self.af.write('draw color blue\n')
            return True
        else:
            self.af.write('draw color red\n')
            return True

class NICS_parser_g09(NICS_parser):
    """
    Parse Gaussian NICS calculations.
    """
    def read(self, logfile, lvprt=1):
        self.NICS_data = []
        with open(logfile, 'r') as f:
            Bqind = 0
            while True:
                try:
                    line = next(f)
                except StopIteration:
                    print("Finished parsing %s"%logfile)
                    break

                if line[0:4] == ' Bq ':
                    (x, y, z) = map(float, line.split()[1:4])
                    self.NICS_data.append(NICS_point(x, y, z))

                if 'Bq   Isotropic' in line:
                    NICS_iso = float(line.split()[4])
                    self.NICS_data[Bqind].set_iso(NICS_iso)

                    tensor = []
                    for i in range(3):
                        words = next(f).split()
                        tensor.append([float(words[1]), float(words[3]), float(words[5])])
                    self.NICS_data[Bqind].set_tensor(tensor)
                    self.NICS_data[Bqind].diag()

                    Bqind += 1

        if lvprt >= 1:
            print(" *** Printing NICS and eigenvalues ***")
            for ipoint, point in enumerate(self.NICS_data):
                print("P%i ->"%ipoint, point)

class NICS_parser_QC(NICS_parser):
    """
    Parse Q-Chem NICS calculations.
    """
    def read(self, logfile, lvprt=2):
        print("Reading Q-Chem information")
        self.NICS_data = []
        with open(logfile, 'r') as f:
            Bqind = 0
            while True:
                try:
                    line = next(f)
                except StopIteration:
                    print("Finished parsing %s"%logfile)
                    break

                if line[0:3] == '@He':
                    (x, y, z) = map(float, line.split()[1:4])
                    self.NICS_data.append(NICS_point(x, y, z))

                if 'ATOM  GH' in line:
                    while True:
                        line = next(f)

                        if 'total shielding tensor' in line:
                            line = next(f)
                            NICS_iso = float(line.split()[-1])
                            self.NICS_data[Bqind].set_iso(NICS_iso)

                            line = next(f)
                            tensor = []
                            for i in range(3):
                                words = next(f).split()
                                tensor.append([float(words[0]), float(words[1]), float(words[2])])
                            self.NICS_data[Bqind].set_tensor(tensor)
                            self.NICS_data[Bqind].diag()

                            Bqind += 1
                            break

        if lvprt >= 1:
            print(" *** Printing NICS and eigenvalues ***")
            for ipoint, point in enumerate(self.NICS_data):
                print("P%i ->"%ipoint, point)

class NICS_parser_TM(NICS_parser):
    """
    Parse TURBOMOLE NICS calculations.
    """
    def read(self, logfile, lvprt=2):
        print("Reading TURBOMOLE information")
        self.NICS_data = []
        with open(logfile, 'r') as f:
            Bqind = 0
            while True:
                try:
                    line = next(f)
                except StopIteration:
                    print("Finished parsing %s"%logfile)
                    break

                if '  atomic coordinates  ' in line:
                    while True:
                        line = next(f)
                        words = line.split()
                        if not len(words) == 6:
                            break
                        el = words[3]
                        if el == 'q':
                            (x, y, z) = map(float, line.split()[0:3])
                            x *= units.length['A']
                            y *= units.length['A']
                            z *= units.length['A']
                            self.NICS_data.append(NICS_point(x, y, z))

                if 'ATOM  q' in line:
                    while True:
                        line = next(f)

                        if 'total magnetic shielding' in line:
                            line = next(f)
                            NICS_iso = float(line.split()[-1])
                            self.NICS_data[Bqind].set_iso(NICS_iso)

                            line = next(f)
                            tensor = []
                            for i in range(3):
                                words = next(f).split()
                                tensor.append([float(words[0]), float(words[1]), float(words[2])])
                            self.NICS_data[Bqind].set_tensor(tensor)
                            self.NICS_data[Bqind].diag()

                            Bqind += 1
                            break

        if lvprt >= 1:
            print(" *** Printing NICS and eigenvalues ***")
            for ipoint, point in enumerate(self.NICS_data):
                print("P%i ->"%ipoint, point)


class base_parser:
    """
    Base parser for approximate NICS.
    """
    
    def __init__(self, radius, state=0, logfile=None):
        self.approx_nics_data_l = []
        self.approx_nics_data_v = []
        self.approx_nics_data_m = []
        self.r = radius
        self.state = state
        if not logfile is None:
            self.read(logfile)

    def approx_nics(self): # TODO: move to base class
        a = 0.00729735252050556
        m = 10**6
        print([point.dx2_dy2 for point in self.approx_nics_data_l])
        sum_l = sum(point.dx2_dy2 for point in self.approx_nics_data_l)
        self.ap_n_l = -(a**2 / 2 /self.r**3 * sum_l * m)

        sum_v = sum(point.px2_py2 for point in self.approx_nics_data_v)
        self.ap_n_v = -(a**2 / 2 /self.r**3 * sum_v * m)

        sum_m = sum(point.mz2 for point in self.approx_nics_data_m)
        self.ap_n_m = a**2 /self.r**3 * sum_m * m

    def read(self, logfile):
        raise NotImplementedError

    def print_data(self, outfile = "approx_nics.txt"):
        self.approx_nics()

        print("The approximate NICS value diamagnetic(length) is: %10.6f\n"%self.ap_n_l)
        print("The approximate NICS value diamagnetic(velocity) is: %10.6f\n"%self.ap_n_v)
        print("The approximate NICS value paramagnetic(magnetic) is: %10.6f\n"%self.ap_n_m)
        print("Approximate total NICS (length + ang. mom.): %10.6f"%(self.ap_n_l + self.ap_n_m))
        print("Approximate total NICS (veloc. + ang. mom.): %10.6f"%(self.ap_n_v + self.ap_n_m))       

class len_parser_point:
    
    def __init__(self, line):
        self.parse_transitions(line)
        
#    def __str__(self):
#        outstr = "Length dipole moment values are (% .15s, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f)" % (self.t, self.e1, self.e2, self.w, self.f, self.d, self.x, self.y, self.z, self.dx2_dy2)
#        return outstr

    def parse_transitions(self, line):
        words = line.replace('->', ' ').split()
        self.t = "%s -> %s"%(words[0], words[1])
        self.e1 = float(words[2])
        self.f =  float(words[5])
        self.x, self.y, self.z = float(words[7]), float(words[8]), float(words[9])
        self.dx2_dy2 = self.x**2 + self.y**2         
    
    def get_data(self):
        outstr = "% 13.13s % 12.6f % 12.2f % 12.2f % 12.5f % 12.5f % 12.6f"%(self.t, self.e1, self.f, self.x, self.y, self.z, self.dx2_dy2)
        return outstr + '\n'

    def get_header(self):
        outstr = f"{'Transition':<13}{'Energy (eV)':>15}{'Energy (cm-1)':>14}{'Wavelength':>12}{'Frequency':>12}{'D2 (au**2)':>14}{'DX (au)':>10}{'DY (au)':>13}{'DZ (au)':>13}{'DX^2+DY^2':>15}\n"#"% 6s %10s %11s %11s %7s %11s %7s %8s %8s %8s"%('Transition', 'E(eV)', 'E(cm-1)', 'Wavelen', 'Freq', 'D2(au**2)', 'DX(au)', 'DY(au)', 'DZ(au)', 'DX^2+DY^2')
        return outstr + '\n'


class vel_parser_point:
    
    def __init__(self, line):
        self.parse_transitions(line)

#    def __str__(self):

 #       outstr = "velocity dipole moment values are (% .15s, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f)" % (self.t, self.e1, self.e2, self.w, self.f, self.p, self.x, self.y, self.z, self.px2_py2)
  #      return outstr

    def parse_transitions(self, line):
        words = line.replace('->', ' ').split()
        self.t = "%s -> %s"%(words[0], words[1])
        self.e1 = float(words[2])
        self.f = float(words[5])
        self.x, self.y, self.z = float(words[7]), float(words[8]), float(words[9])
        self.px2_py2 = (self.x**2 + self.y**2) / (self.e1 / units.energy['eV'])**2

    
    def get_data_v(self):
        outstr = "% 13.13s % 12.6f % 12.2f % 12.2f % 12.5f % 12.5f % 12.6f % 12.6f % 12.6f % 12.6f"%(self.t, self.e1, self.e2, self.w, self.f, self.p, self.x, self.y, self.z, self.px2_py2)
        return outstr + '\n'

    def get_header_v(self):
        outstr = f"{'Transition':<13}{'Energy (eV)':>15}{'Energy (cm-1)':>14}{'Wavelength':>12}{'Frequency':>12}{'P2 (au**2)':>14}{'PX (au)':>10}{'PY (au)':>13}{'PZ (au)':>13}{'PX^2+PY^2/dE':>16}\n"
        return outstr + '\n'

class mag_parser_point:

    def __init__(self, line):
        self.parse_transitions(line)

        
    def __str__(self):

        outstr = "Magnetic dipole moment values are (% .15s, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f, % .5f)" % (self.t, self.e1, self.e2, self.w, self.r, self.x, self.y, self.z, self.mz2)
        return outstr

    def parse_transitions(self, line):
        words = line.replace('->', ' ').split()
        self.t = "%s -> %s"%(words[0], words[1])
        self.e1 = float(words[2])
        self.z = float(words[8])
        self.mz2 = self.z**2 / (self.e1/units.energy['eV'])
    
    def get_data_m(self):
        outstr = "% 13.13s % 12.6f % 12.2f % 12.2f % 12.5f % 12.6f % 12.6f % 12.6f % 12.6f"%(self.t, self.e1, self.e2, self.w, self.r, self.x, self.y, self.z, self.mz2)
        return outstr + '\n'

    def get_header_m(self):
        outstr = f"{'Transition':<13}{'Energy (eV)':>15}{'Energy (cm-1)':>14}{'Wavelength':>12}{'R (1e40*cgs)':>14}{'MX (au)':>9}{'MY (au)':>13}{'MZ (au)':>13}{'MZ^2/dE':>13}\n"
        return outstr + '\n'


class parser_orca_approx(base_parser):

    def read(self, logfile, state=0):
        if self.state == 0:
            self.header_l = '  ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS'
            self.header_v = '  ABSORPTION SPECTRUM VIA TRANSITION VELOCITY DIPOLE MOMENTS'
            self.header_m = '  CD SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS'
            self.transition = (' 0-1', ' 0-3')
        elif self.state >= 1:
            self.header_l = 'TRANSIENT ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS'
            self.header_v = 'TRANSIENT ABSORPTION SPECTRUM VIA TRANSITION VELOCITY DIPOLE MOMENTS'
            self.header_m = 'TRANSIENT CD SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS'
            self.transition = (f' {self.state}-1', f' {self.state}-3')

        print("reading orca DIPOLE MOMENTS")
        with open(logfile, 'r') as file:
            while True: 
                try:
                    line = next(file)
                except StopIteration:
                    print("Finished parsing DIPOLE MOMENTS")
                    break
                
 #               if 'NRoots' in line:
  #                  n_l = int(line.split()[-1])
   #                 n_v = int(line.split()[-1])
    #                n_m = int(line.split()[-1])
     #               print("Reading", n_v, "states")
      #              continue
                
                if self.header_l in line:
                    for i in range(4): line = next(file)
                    while True:
                        line = next(file)
                        if len(line) < 5 or '----' in line:
                            break
                        if any(t in line for t in self.transition):
                            self.approx_nics_data_l.append(len_parser_point(line))
                            
                if self.header_v in line:
                    for i in range(4): line = next(file)
                    while True:
                        line = next(file)
                        if len(line) < 5 or '----' in line:
                            break

                        if any(t in line for t in self.transition):
                            self.approx_nics_data_v.append(vel_parser_point(line))

                   
                if self.header_m in line:
                    for i in range(4): line = next(file)
                    while True:
                        line = next(file)
                        if len(line) < 5 or '----' in line:
                            break
    
                        if any(t in line for t in self.transition):
                            self.approx_nics_data_m.append(mag_parser_point(line))

