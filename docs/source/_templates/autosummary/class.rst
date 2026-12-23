{{ fullname | escape | underline }}

.. currentmodule:: {{ module }}

.. autoclass:: {{ objname }}
   :members:
   :show-inheritance:

   {% set public_methods = methods | reject('equalto', '__init__') | list %}
   {% if public_methods %}
   .. rubric:: Methods

   .. hlist::
      :columns: 3

   {% for item in public_methods %}
      * :py:meth:`~{{ fullname }}.{{ item }}`
   {%- endfor %}
   {% endif %}
