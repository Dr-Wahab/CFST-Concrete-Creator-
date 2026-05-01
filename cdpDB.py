# -*- coding: utf-8 -*-
# CFST Concrete Creator GUI v4.7.0
# Compact menu-based dialog for Abaqus/CAE 2024/2025.
import os
from rsg.rsgGui import *

thisDir = os.path.dirname(os.path.abspath(__file__))

dialogBox = RsgDialog(
    title='CFST Concrete Creator v4.7.0 (CDP)',
    kernelModule='cdp_kernel',
    kernelFunction='runCDP',
    includeApplyBtn=False,
    includeSeparator=True,
    okBtnText='Create',
    applyBtnText='Apply',
    execDir=thisDir
)

# Keep the window short enough for laptop screens.
for _fn in ('setInitialSize', 'setDefaultSize', 'resize'):
    try:
        getattr(dialogBox, _fn)(920, 720)
        break
    except Exception:
        pass

# -----------------------------------------------------------------------
# Basic
# -----------------------------------------------------------------------
frmBasic = RsgHorizontalFrame(name='frmBasic', p='DialogBox', layout='LAYOUT_FILL_X')
RsgTextField(p='frmBasic', fieldType='String', ncols=20, labelText='Model', keyword='model', default='Model-1')
RsgTextField(p='frmBasic', fieldType='String', ncols=20, labelText='Mat base', keyword='matname', default='C30')

RsgSeparator(p='DialogBox')

# -----------------------------------------------------------------------
# 1. CDP laws first
# -----------------------------------------------------------------------
RsgGroupBox(name='grpCDPLaws', p='DialogBox', text='1. CDP laws and concrete material', layout='LAYOUT_FILL_X')
frmLawA = RsgHorizontalFrame(name='frmLawA', p='grpCDPLaws', layout='LAYOUT_FILL_X')
colA1 = RsgVerticalFrame(name='colA1', p='frmLawA', layout='LAYOUT_FILL_X')
colA2 = RsgVerticalFrame(name='colA2', p='frmLawA', layout='LAYOUT_FILL_X')
colA3 = RsgVerticalFrame(name='colA3', p='frmLawA', layout='LAYOUT_FILL_X')
colA4 = RsgVerticalFrame(name='colA4', p='frmLawA', layout='LAYOUT_FILL_X')

cmbCode = RsgComboBox(name='cmbCode', p='colA1', text='Code / base law', keyword='codeBasis', default='GB50010 (tables + Appendix C)')
RsgListItem(p='cmbCode', text='GB50010 (tables + Appendix C)')
RsgListItem(p='cmbCode', text='LEGACY (existing)')
RsgTextField(p='colA1', fieldType='Float', ncols=10, labelText='Fc/grade MPa', keyword='fc', default='30.0')

cmbCModel = RsgComboBox(name='cmbCModel', p='colA2', text='Confinement law', keyword='confinementModel', default='TAOET2013')
RsgListItem(p='cmbCModel', text='JT2001')
RsgListItem(p='cmbCModel', text='JT2007')
RsgListItem(p='cmbCModel', text='MANDER1988')
RsgListItem(p='cmbCModel', text='TAOET2013')
RsgListItem(p='cmbCModel', text='HAN2007')
RsgListItem(p='cmbCModel', text='EC4_CIR')
RsgTextField(p='colA2', fieldType='Float', ncols=10, labelText='Ft override', keyword='ftcustom', default='0.0')

RsgTextField(p='colA3', fieldType='Float', ncols=10, labelText='Ec override', keyword='Ecoverride', default='0.0')
RsgTextField(p='colA3', fieldType='Float', ncols=10, labelText='Dilation', keyword='dil', default='36.0')

RsgTextField(p='colA4', fieldType='Float', ncols=10, labelText='nu', keyword='meu', default='0.20')
RsgTextField(p='colA4', fieldType='Float', ncols=10, labelText='Viscosity', keyword='visc', default='0.001')

frmLawB = RsgHorizontalFrame(name='frmLawB', p='grpCDPLaws', layout='LAYOUT_FILL_X')
RsgTextField(p='frmLawB', fieldType='Float', ncols=8, labelText='ecc', keyword='exc', default='0.1')
RsgTextField(p='frmLawB', fieldType='Float', ncols=8, labelText='fb0/fc0', keyword='fb0fc0', default='1.16')
RsgTextField(p='frmLawB', fieldType='Float', ncols=8, labelText='K', keyword='kshape', default='0.667')
RsgTextField(p='frmLawB', fieldType='Float', ncols=10, labelText='density', keyword='density', default='2.4e-9')
RsgTextField(p='frmLawB', fieldType='Float', ncols=8, labelText='tension rec.', keyword='tr', default='0.0')
RsgTextField(p='frmLawB', fieldType='Float', ncols=8, labelText='comp rec.', keyword='cr', default='1.0')

RsgSeparator(p='DialogBox')

# -----------------------------------------------------------------------
# 2. Section menu
# -----------------------------------------------------------------------
RsgGroupBox(name='grpSection', p='DialogBox', text='2. Section menu and geometry', layout='LAYOUT_FILL_X')
frmSecA = RsgHorizontalFrame(name='frmSecA', p='grpSection', layout='LAYOUT_FILL_X')
colS1 = RsgVerticalFrame(name='colS1', p='frmSecA', layout='LAYOUT_FILL_X')
colS2 = RsgVerticalFrame(name='colS2', p='frmSecA', layout='LAYOUT_FILL_X')
colS3 = RsgVerticalFrame(name='colS3', p='frmSecA', layout='LAYOUT_FILL_X')
colS4 = RsgVerticalFrame(name='colS4', p='frmSecA', layout='LAYOUT_FILL_X')

cmbSect = RsgComboBox(name='cmbSect', p='colS1', text='Section type', keyword='sectionType', default='L_SHAPE')
RsgListItem(p='cmbSect', text='MANUAL_AC_AS_P')
RsgListItem(p='cmbSect', text='CIRCULAR')
RsgListItem(p='cmbSect', text='HOLLOW_CIRCULAR')
RsgListItem(p='cmbSect', text='RECTANGULAR')
RsgListItem(p='cmbSect', text='L_SHAPE')
RsgListItem(p='cmbSect', text='T_SHAPE')
RsgListItem(p='cmbSect', text='MULTICELL')
RsgTextField(p='colS1', fieldType='Float', ncols=10, labelText='D/H mm', keyword='sectionD', default='200.0')

RsgTextField(p='colS2', fieldType='Float', ncols=10, labelText='B/W mm', keyword='sectionB', default='200.0')
RsgTextField(p='colS2', fieldType='Float', ncols=10, labelText='tube t mm', keyword='sectionT', default='3.5')

RsgTextField(p='colS3', fieldType='Float', ncols=10, labelText='void D mm', keyword='sectionVoidD', default='0.0')
RsgTextField(p='colS3', fieldType='Float', ncols=10, labelText='leg width', keyword='sectionLegWidth', default='100.0')

RsgTextField(p='colS4', fieldType='Float', ncols=10, labelText='fy MPa', keyword='fy', default='244.0')
RsgTextField(p='colS4', fieldType='Float', ncols=10, labelText='void B mm', keyword='sectionVoidB', default='0.0')

frmSecB = RsgHorizontalFrame(name='frmSecB', p='grpSection', layout='LAYOUT_FILL_X')
cmbStiff = RsgComboBox(name='cmbStiff', p='frmSecB', text='Stiffener', keyword='sectionStiffenerMode', default='NON_EXTENDED')
RsgListItem(p='cmbStiff', text='NONE')
RsgListItem(p='cmbStiff', text='NON_EXTENDED')
RsgListItem(p='cmbStiff', text='EXTENDED')
RsgTextField(p='frmSecB', fieldType='Float', ncols=9, labelText='Ls mm', keyword='sectionStiffenerLength', default='80.0')
RsgTextField(p='frmSecB', fieldType='Float', ncols=9, labelText='ts mm', keyword='sectionStiffenerThickness', default='3.5')

frmSecC = RsgHorizontalFrame(name='frmSecC', p='grpSection', layout='LAYOUT_FILL_X')
RsgTextField(p='frmSecC', fieldType='Float', ncols=9, labelText='Ac manual', keyword='Ac', default='0.0')
RsgTextField(p='frmSecC', fieldType='Float', ncols=9, labelText='As manual', keyword='As', default='0.0')
RsgTextField(p='frmSecC', fieldType='Float', ncols=9, labelText='P manual', keyword='P', default='0.0')
RsgTextField(p='frmSecC', fieldType='String', ncols=24, labelText='Cell A_i', keyword='cellAreas', default='')
RsgTextField(p='frmSecC', fieldType='String', ncols=24, labelText='Cell P_i', keyword='cellPerimeters', default='')

RsgSeparator(p='DialogBox')

# -----------------------------------------------------------------------
# 3. Confinement controls
# -----------------------------------------------------------------------
RsgGroupBox(name='grpConf', p='DialogBox', text='3. Confinement controls', layout='LAYOUT_FILL_X')
frmConA = RsgHorizontalFrame(name='frmConA', p='grpConf', layout='LAYOUT_FILL_X')
colF1 = RsgVerticalFrame(name='colF1', p='frmConA', layout='LAYOUT_FILL_X')
colF2 = RsgVerticalFrame(name='colF2', p='frmConA', layout='LAYOUT_FILL_X')
colF3 = RsgVerticalFrame(name='colF3', p='frmConA', layout='LAYOUT_FILL_X')
colF4 = RsgVerticalFrame(name='colF4', p='frmConA', layout='LAYOUT_FILL_X')

cmbConf = RsgComboBox(name='cmbConf', p='colF1', text='Confinement', keyword='confinementMode', default='CFST (Ac, As, P)')
RsgListItem(p='cmbConf', text='NONE')
RsgListItem(p='cmbConf', text='CFST (Ac, As, P)')
RsgTextField(p='colF1', fieldType='Float', ncols=9, labelText='phi', keyword='phi', default='0.5')

RsgTextField(p='colF2', fieldType='Float', ncols=9, labelText='fl override', keyword='fl_override', default='0.0')
RsgTextField(p='colF2', fieldType='Float', ncols=9, labelText='ke override', keyword='ke_override', default='0.0')

RsgTextField(p='colF3', fieldType='Float', ncols=9, labelText='eta corner', keyword='lShapeEtaCorner', default='0.08')
RsgTextField(p='colF3', fieldType='Float', ncols=9, labelText='eta stiff', keyword='lShapeEtaStiffener', default='0.05')

RsgTextField(p='colF4', fieldType='Float', ncols=9, labelText='eta re-ent', keyword='lShapeEtaReentrant', default='0.01')
RsgTextField(p='colF4', fieldType='Float', ncols=9, labelText='eta flat', keyword='lShapeEtaFlat', default='0.02')

frmConB = RsgHorizontalFrame(name='frmConB', p='grpConf', layout='LAYOUT_FILL_X')
RsgTextField(p='frmConB', fieldType='Float', ncols=7, labelText='a1/B', keyword='lShapeCornerDepthRatio', default='0.30')
RsgTextField(p='frmConB', fieldType='Float', ncols=7, labelText='a2 mm', keyword='sectionStiffenerBandWidth', default='20.0')
RsgTextField(p='frmConB', fieldType='Float', ncols=7, labelText='a3/B', keyword='lShapeReentrantDepthRatio', default='0.40')
RsgTextField(p='frmConB', fieldType='Float', ncols=7, labelText='auto alpha', keyword='lShapeAutoAlpha', default='0.09')
RsgTextField(p='frmConB', fieldType='Float', ncols=7, labelText='corner penalty', keyword='cornerPenalty', default='0.90')
RsgTextField(p='frmConB', fieldType='Float', ncols=9, labelText='multicell As stiff', keyword='stiffenerSteelArea', default='0.0')
RsgTextField(p='frmConB', fieldType='Float', ncols=7, labelText='stiff eff', keyword='stiffenerEfficiency', default='0.75')

# Legacy aliases kept out of the user workflow but required by older kernel paths.
# They are defaulted by the kernel when not supplied.

RsgSeparator(p='DialogBox')

# -----------------------------------------------------------------------
# 4. Tension softening and numerical controls
# -----------------------------------------------------------------------
RsgGroupBox(name='grpNum', p='DialogBox', text='4. Tension softening and numerical controls', layout='LAYOUT_FILL_X')
frmNumA = RsgHorizontalFrame(name='frmNumA', p='grpNum', layout='LAYOUT_FILL_X')
colN1 = RsgVerticalFrame(name='colN1', p='frmNumA', layout='LAYOUT_FILL_X')
colN2 = RsgVerticalFrame(name='colN2', p='frmNumA', layout='LAYOUT_FILL_X')
colN3 = RsgVerticalFrame(name='colN3', p='frmNumA', layout='LAYOUT_FILL_X')
colN4 = RsgVerticalFrame(name='colN4', p='frmNumA', layout='LAYOUT_FILL_X')

cmbSoft = RsgComboBox(name='cmbSoft', p='colN1', text='Softening', keyword='softeningMode', default='FRACTURE_ENERGY (crack-band)')
RsgListItem(p='cmbSoft', text='NONE (strain-based)')
RsgListItem(p='cmbSoft', text='FRACTURE_ENERGY (crack-band)')
RsgTextField(p='colN1', fieldType='Float', ncols=8, labelText='lch mm', keyword='lch', default='25.0')

cmbType = RsgComboBox(name='cmbType', p='colN2', text='Table', keyword='tensionType', default='STRAIN (default)')
RsgListItem(p='cmbType', text='STRAIN (default)')
RsgListItem(p='cmbType', text='DISPLACEMENT (if supported)')
RsgTextField(p='colN2', fieldType='Float', ncols=8, labelText='dmax', keyword='dmax', default='16.0')

cmbGf = RsgComboBox(name='cmbGf', p='colN3', text='Gf law', keyword='GfFormula', default='MC2010')
RsgListItem(p='cmbGf', text='MC90')
RsgListItem(p='cmbGf', text='MC2010')
RsgTextField(p='colN3', fieldType='Float', ncols=8, labelText='Gf ovrd', keyword='Gf', default='0.0')

cmbShape = RsgComboBox(name='cmbShape', p='colN4', text='Shape', keyword='softeningShape', default='LINEAR')
RsgListItem(p='cmbShape', text='LINEAR')
RsgListItem(p='cmbShape', text='BILINEAR')
RsgTextField(p='colN4', fieldType='Float', ncols=8, labelText='nPts', keyword='nPts', default='60.0')

frmNumB = RsgHorizontalFrame(name='frmNumB', p='grpNum', layout='LAYOUT_FILL_X')
cmbMember = RsgComboBox(name='cmbMember', p='frmNumB', text='Member', keyword='memberType', default='RCC (reinforced)')
RsgListItem(p='cmbMember', text='RCC (reinforced)')
RsgListItem(p='cmbMember', text='Plain concrete')
RsgTextField(p='frmNumB', fieldType='Float', ncols=8, labelText='keep', keyword='keepRatio', default='0.8')
RsgTextField(p='frmNumB', fieldType='Float', ncols=8, labelText='comp onset', keyword='compOnsetRatio', default='1.0')
RsgTextField(p='frmNumB', fieldType='Float', ncols=8, labelText='comp ramp', keyword='compRampFactor', default='0.20')
RsgTextField(p='frmNumB', fieldType='Float', ncols=8, labelText='comp scale', keyword='compScale', default='1.0')
RsgTextField(p='frmNumB', fieldType='Float', ncols=8, labelText='tens onset', keyword='tensOnsetRatio', default='1.0')
RsgTextField(p='frmNumB', fieldType='Float', ncols=8, labelText='tens ramp', keyword='tensRampFactor', default='0.20')
RsgTextField(p='frmNumB', fieldType='Float', ncols=8, labelText='tens scale', keyword='tensScale', default='1.0')

frmNumC = RsgHorizontalFrame(name='frmNumC', p='grpNum', layout='LAYOUT_FILL_X')
RsgTextField(p='frmNumC', fieldType='Float', ncols=8, labelText='resid T', keyword='residualTensionRatio', default='0.10')
RsgTextField(p='frmNumC', fieldType='Float', ncols=8, labelText='resid C', keyword='compressionResidualRatio', default='0.02')
RsgTextField(p='frmNumC', fieldType='String', ncols=48, labelText='CSV export dir', keyword='exportDir', default='')

dialogBox.show()
