{#- For each module with functions chosen by preset: where the new ones are,
    what to call the two, and (if they have names) the legacy and the new one. -#}
{%- set v2_module, kind, legacy, new = {
    "scanpy.pl": ("scanpy.plotting._v2", "backend", "matplotlib", "HoloViews"),
    "scanpy.pp": ("scanpy.neighbors._v2", "version", none, none),
}[module] -%}
{{ fullname | escape | underline}}

.. currentmodule:: {{ module }}

.. note::
   Both {{ kind }}s are accessible as ``{{ fullname }}``.
   The active {{ kind }} is chosen by :attr:`scanpy.settings.preset`:
   the default is the legacy {{ legacy ~ " " if legacy }}{{ kind }};
   set it to :attr:`scanpy.Preset.ScanpyV2Preview` to use the {{ new or "new" }} {{ kind }}.

.. tab-set::

   .. tab-item:: New{{ " (" ~ new ~ ")" if new }}
      :sync: scanpy-preset-v2

      .. autofunction:: {{ v2_module }}.{{ objname }}
         :no-index:

   .. tab-item:: Legacy{{ " (" ~ legacy ~ ")" if legacy }}
      :sync: scanpy-preset-legacy

      .. autofunction:: {{ objname }}
