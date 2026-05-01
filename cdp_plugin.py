# -*- coding: utf-8 -*-
# CFST Concrete Creator — plug-in registrar  v4.6.2
# Registers the GUI (cdpDB.py) and kernel (cdp_kernel.py) with Abaqus/CAE 2024/2025.
import os

try:
    from abaqusGui import getAFXApp, Activator, AFXMode

    thisDir = os.path.dirname(os.path.abspath(__file__))
    toolset = getAFXApp().getAFXMainWindow().getPluginToolset()

    kernelInitString = (
        "import sys, os\n"
        "p=%r\n"
        "if p not in sys.path:\n"
        "    sys.path.insert(0, p)\n"
        "import cdp_kernel\n"
    ) % (thisDir,)

    toolset.registerGuiMenuButton(
        buttonText='CFST Concrete Creator v4.6.2',
        object=Activator(os.path.join(thisDir, 'cdpDB.py')),
        messageId=AFXMode.ID_ACTIVATE,
        icon=None,
        kernelInitString=kernelInitString,
        applicableModules=('Part', 'Property', 'Assembly', 'Step',
                           'Interaction', 'Load', 'Mesh', 'Job', 'Visualization')
    )

except Exception:
    try:
        import traceback
        thisDir = os.path.dirname(os.path.abspath(__file__))
        with open(os.path.join(thisDir, 'cdp_plugin_load_error.txt'), 'w') as f:
            f.write(traceback.format_exc())
    except Exception:
        pass
