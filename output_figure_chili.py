import numpy as np
import matplotlib.pyplot as plt
import os
from matplotlib import cm
import matplotlib.gridspec as gridspec
import matplotlib
import copy

def load_wong_colormap():
	colors=[
			'#000000',
			'#e69f00',
			'#56b4e9',
			'#009e73',
			'#f0e442',
			'#0072b2',
			'#d55e00',
			'#cc79a7',
			]
	return colors

def two_panel_output_figure(files):
	fig=plt.figure(figsize=(6,3))
	gs=gridspec.GridSpec(1,2,wspace=0.4,hspace=0.05,figure=fig)
	ax_temp=plt.subplot(gs[0,0])
	ax_phi=plt.subplot(gs[0,1],sharex=ax_temp)
	ax_temp.set_ylabel(r'Surface Temperature (K)')
	ax_temp.set_xlabel(r'Time (yr)')
	ax_temp.set_xscale('log')
	ax_phi.set_ylabel(r'Melt Fraction')
	ax_phi.set_xlabel(r'Time (yr)')
	ax_temp.set_ylim([200,3000])
	xlim_inf=9e4
	ax_temp.set_xlim([xlim_inf,1e9])
	ax_phi.set_ylim([0,1])
	colors=cm.plasma(np.linspace(0,1,len(files)))
	colors[-1]=matplotlib.colors.to_rgba('gold')
	colors=load_wong_colormap()
	
	color_wong=load_wong_colormap()
	color_par='black'
	for ifile,filename in enumerate(files):
		times,T,pH2O,phi=np.loadtxt(filename,unpack=True,delimiter=',',skiprows=1)
		ax_temp.plot(times,T,color=colors[ifile])
		model_name=filename.split('/')[-1].split('.csv')[0].split('-')[0]
		ax_temp.text(xlim_inf*2,2980-180*ifile,'%s'%(model_name),color=colors[0],va='top',ha='left')
		ax_phi.plot(times,phi,color=colors[ifile])
	
	temps=[300,1000]
	for temp in temps:
		ax_temp.axhline(y=temp,xmin=0,xmax=1,color=color_par,linestyle='dashed',linewidth=1)
		ax_temp.text(xlim_inf*2,temp,r'$T_s=$'+'%.0f K'%(temp),color=color_par,va='bottom',ha='left')

	color_taus='silver'
	taus=[1e8,4e9]
	for itau,tau in enumerate(taus):
		ax_temp.axvline(x=tau,ymin=0,ymax=1,color=color_taus,linestyle='dotted',linewidth=1)
		if itau==0:
			ax_temp.text(tau,2400,r'$\tau_1=10^{8}$ yr', color=color_taus, rotation=90, va='center',ha='right')
		else:
			ax_temp.text(tau,2400,r'$\tau_2=4 \times 10^{9}$ yr', color=color_taus, rotation=90, va='center',ha='right')

	plt.subplots_adjust(left=0.13,bottom=0.15,right=0.96,top=0.96)


if __name__ == "__main__":
	files_earth=[
			'Protocol_runs/GOOEY/GOOEY-Earth.csv',
			# 'model2.txt',
			# 'model3.txt',
			]
	two_panel_output_figure(files_earth)

	files_T1b=[
			'Protocol_runs/GOOEY/GOOEY-T1b.csv',
			# 'model2.txt',
			# 'model3.txt',
			]
	two_panel_output_figure(files_T1b)

	plt.show()










