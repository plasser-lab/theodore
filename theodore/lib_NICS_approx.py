"""
Routines for approximating NICS via sum over states expressions.

Author: James Turner
Date: Nov. 2026
"""

#import numpy
from theodore import units

class base_parser:
    """
    Base parser for approximate NICS.
    """
    
    def __init__(self, radius, state=0, logfile=None):
        self.approx_nics_data_l = []
        self.approx_nics_data_v = []
        self.approx_nics_data_m = []
        self.r = radius / units.length['A']
        self.state = state
        if not logfile is None:
            self.read(logfile)

    def approx_nics(self): 
        a = 1 / units.constants['c0'] 
        m = 10**6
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

        print("The approximate NICS value diamagnetic(length) is: %10.4f\n"%self.ap_n_l)
        print("The approximate NICS value diamagnetic(velocity) is: %10.4f\n"%self.ap_n_v)
        print("The approximate NICS value paramagnetic(magnetic) is: %10.4f\n"%self.ap_n_m)
        print("Approximate total NICS (length + ang. mom.): %10.2f"%(self.ap_n_l + self.ap_n_m))
        print("Approximate total NICS (veloc. + ang. mom.): %10.2f"%(self.ap_n_v + self.ap_n_m))       

class len_parser_point:
    
    def __init__(self, line):
        self.parse_transitions(line)

    def parse_transitions(self, line):
        words = line.replace('->', ' ').split()
        self.t = "%s -> %s"%(words[0], words[1])
        self.e1 = float(words[2])
        self.f =  float(words[5])
        self.x, self.y, self.z = float(words[7]), float(words[8]), float(words[9])
        self.dx2_dy2 = self.x**2 + self.y**2       

    def get_data(self):
        outstr = "% 13.13s % 12.8f % 12.8f % 12.8f % 12.8f % 12.8f % 12.8f"%(self.t, self.e1, self.f, self.x, self.y, self.z, self.dx2_dy2)
        return outstr + '\n'

class vel_parser_point:
    
    def __init__(self, line):
        self.parse_transitions(line)

    def parse_transitions(self, line):
        words = line.replace('->', ' ').split()
        self.t = "%s -> %s"%(words[0], words[1])
        self.e1 = float(words[2])
        self.f = float(words[5])
        self.x, self.y, self.z = float(words[7]), float(words[8]), float(words[9])
        self.px2_py2 = (self.x**2 + self.y**2) / (self.e1 / units.energy['eV'])**2

    def get_data_v(self):
        outstr = "% 13.13s % 12.8f % 12.8f % 12.8f % 12.8f % 12.8f % 12.8f"%(self.t, self.e1, self.f, self.x, self.y, self.z, self.px2_py2)
        return outstr + '\n'

class mag_parser_point:

    def __init__(self, line):
        self.parse_transitions(line)

    def parse_transitions(self, line):
        words = line.replace('->', ' ').split()
        self.t = "%s -> %s"%(words[0], words[1])
        self.e1 = float(words[2])
        self.z = float(words[8])
        self.mz2 = self.z**2 / (self.e1/units.energy['eV'])
    
    def get_data_m(self):
        outstr = "% 13.13s % 12.8f % 12.8f % 12.8f"%(self.t, self.e1, self.z, self.mz2)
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

        print("Reading orca DIPOLE MOMENTS")
        with open(logfile, 'r') as file:
            while True: 
                try:
                    line = next(file)
                except StopIteration:
                    print("Finished parsing DIPOLE MOMENTS")
                    break
                
                if self.header_l in line:
                    for i in range(4): line = next(file)
                    while True:
                        line = next(file)

                        if len(line) < 5 or '----' in line:
                            break
                        if any(self.t in line for self.t in self.transition):
                            self.approx_nics_data_l.append(len_parser_point(line))
                            
                if self.header_v in line:
                    for i in range(4): line = next(file)
                    while True:
                        line = next(file)
                        if len(line) < 5 or '----' in line:
                            break

                        if any(self.t in line for self.t in self.transition):
                            self.approx_nics_data_v.append(vel_parser_point(line))

                   
                if self.header_m in line:
                    for i in range(4): line = next(file)
                    while True:
                        line = next(file)
                        if len(line) < 5 or '----' in line:
                            break
                        if any(self.t in line for self.t in self.transition):
                            self.approx_nics_data_m.append(mag_parser_point(line))

