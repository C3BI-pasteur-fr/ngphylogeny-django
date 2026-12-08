from django.contrib import admin

from .models import UserProfile


@admin.register(UserProfile)
class UserProfileAdmin(admin.ModelAdmin):
    list_display = ['user', 'created_date']
    readonly_fields = ['created_date']
    search_fields = ['user__username', 'user__email']
    ordering = ['-created_date']
