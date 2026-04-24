import xarray as xr
import xarray_lmfit

import matplotlib.pyplot as plt
import hvplot.xarray
import holoviews as hv
from copy import deepcopy
import numpy as np

@xr.register_dataarray_accessor("xpys")
class _XpysDataArray:
    '''Class extending xarray DataArray

    '''

    def __init__(self, xarray_dr):
        self._dr = xarray_dr
        self.fit_result = None
        self.fit_components = None

    def hvplot(self, interactive=True, **kwargs):
        plot = hvplot(self._dr, interactive=interactive, **kwargs)
        return plot

    def integrate(self, dimension="energy", start=None, stop=None, name="integral", **kwargs):
        if start is not None and stop is not None:
            dr = deepcopy(self._dr.sel(indexers={dimension: slice(start, stop)}))
        else:
            dr = deepcopy(self._dr)
        dr.name = name
        return dr.integrate(dimension)

    def fit_evaluate(self, model, fit_range=None):

        if fit_range:
            fit_data = self._dr.sel(energy=fit_range)
        else:
            fit_data = self._dr

        fit_model = model.model
        fit_params = model.params

        # Evaluation
        fit_eval = xr.DataArray(
            fit_model.eval(params=fit_params, x=fit_data.energy.data, y=fit_data.data),
            coords=fit_data.coords,
            dims=fit_data.dims,
            name="fit_eval"
        )

        return fit_eval

    def fit(self, model, fit_range=None):

        if fit_range:
            fit_data = self._dr.sel(energy=fit_range)
        else:
            fit_data = self._dr

        self.fit_evaluate(model, fit_range=fit_range)

        fit_result = fit_data.xlm.modelfit("energy", model=model.model, params=model.params, weights=1 /(np.sqrt(fit_data)))

        fit_result.attrs["modelfit_result"] = fit_result.modelfit_results.data.item()

        self.fit_result = fit_result

        self.fit_components = self._evaluate_components(fit_range=fit_range)

        return fit_result

    def _evaluate_components(self, fit_range=None):

        if fit_range:
            fit_data = self._dr.sel(energy=fit_range)
        else:
            fit_data = self._dr

        components = self.fit_result.modelfit_result.eval_components()

        fit_components = xr.Dataset()

        for component, array in components.items():
            component = component.replace("_", "")
            fit_components[component] = xr.DataArray(
                array,
                coords=fit_data.coords,
                dims=fit_data.dims,
                name=component
                )

        return fit_components

@xr.register_dataset_accessor("xpys")
class _XpysDataset:
    '''Class extending xarray Dataset

    '''

    def __init__(self, xarray_ds):
        self._ds = xarray_ds

    def mean(self, name="mean"):
        if "SUM" in self._ds.data_vars:
            dr = self._ds["SUM"]
        elif "sum" in self._ds.data_vars:
            dr = self._ds["sum"]
        else:
            dr = sum(self._ds[data_var] for data_var in self._ds.data_vars)
            dr = dr / len(self._ds.data_vars)
        dr.name = name
        if "NXtree" in self._ds.attrs:
            dr.attrs["NXtree"] = self._ds.attrs["NXtree"]
        return dr

    def hvplot(self, interactive=True, **kwargs):
        plots = [self._ds[data_var].xpys.hvplot(interactive=interactive, **kwargs) for data_var in self._ds.data_vars]
        if interactive:
            return hv.Overlay(plots).opts(title=get_title(self._ds))
        else:
            fig, ax = plt.subplots(figsize=(5, 3))
            for plot in plots:
                ax.plot(plot.get_xdata(), plot.get_ydata(), color=plot.get_color(), label=plot.get_label())
            plt.close()
            return fig

    def integrate(self, dimension, name="integral"):
        dr = self._ds.xpys.mean()
        return dr.xpys.integrate(dimension=dimension, name=name)

@xr.register_datatree_accessor("xpys")
class _XpysDataTree:
    '''Class extending xarray DataTree

    '''

    def __init__(self, xarray_dt):
        self._dt = xarray_dt

    def mean(self):
        dt_dict = dict()
        for child in self._dt.children:
            ds = self._dt[child].to_dataset()
            dr = ds.xpys.mean()
            dt_dict[child] = dr.to_dataset(promote_attrs=True)
        dt_mean = xr.DataTree.from_dict(dt_dict)
        return dt_mean

    def hvplot(self, interactive=True, **kwargs):
        plots = [self._dt[child].to_dataset().xpys.hvplot(interactive=interactive) for child in self._dt.children]
        if interactive:
            return hv.Layout(plots).opts(**kwargs)
        else:
            return plots

def get_title(obj):
    if "NXtree" in obj.attrs:
        title = str(obj.NXtree.title)
        label = str(obj.NXtree.sample.name)
        return title + " - " + label
    elif isinstance(obj, xr.DataArray):
        title = str(obj.name)
        return title
    else:
        return ""

def hvplot(dr, interactive=True, **kwargs):

    if "label" in kwargs:
        label = kwargs.pop("label")
    else:
        label=get_title(dr)

    if interactive:
        hvplot = hv.Curve(dr, label=label, **kwargs).opts(width=800, height=500, invert_xaxis=True, title=get_title(dr),  tools=['hover'], axiswise=True)
        return hvplot
    else:
        plt.figure(figsize=(5, 3))
        plot = dr.plot(label=label)
        plt.gca().invert_xaxis()
        plt.title(get_title(dr))
        plt.legend()
        plt.close()
        return plot[0]
