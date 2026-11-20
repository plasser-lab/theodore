
from .actions import Action
from .theotools import timeit
from colt.lazyimport import LazyImportCreator, LazyImporter


with LazyImportCreator() as importer:
    theo_header = importer.lazy_import_as('..theo_header', 'theo_header')
    lib_NICS_approx = importer.lazy_import_as('..lib_NICS_approx', 'lib_NICS_approx')
    error_handler = importer.lazy_import_as('..error_handler', 'error_handler')
    cclib_interface = importer.lazy_import_as('..cclib_interface', 'cclib_interface')
    input_options = importer.lazy_import_as('..input_options', 'input_options')

class ApproxNICS(Action):

    name  = 'approx_nics'

    _user_input = """

    # logfile to be parsed
    logfile = :: str
    # State to be used, i.e. -s 0
    state = 0 :: int, alias=s
    # Radius of cyclic molecule (in Ångström)
    radius = 0 :: float, alias=r
    # Name of output file
    ofile = approx_nics.txt :: str, alias=o
    # Quantum chemistry code (orca)
    qccode = orca :: str, alias=q
    """

    _colt_description = 'Read dipole moments and give approximate NICS values in ppm)'

    _lazy_imports = LazyImporter({
            '..theo_header': 'theo_header',
            '..lib_NICS_approx': 'lib_NICS_approx',
            '..error_handler': 'error_handler',
            '..cclib_interface': 'cclib_interface',
            '..input_options': 'input_options',
    })

    @timeit
    def run(logfile, state, radius, ofile, qccode):
        theo_header.print_header(title=__class__._colt_description)

        nv = lib_NICS_approx.parser_orca_approx(radius=radius, state=state)
        nv.read(logfile)
        nv.print_data()
            

